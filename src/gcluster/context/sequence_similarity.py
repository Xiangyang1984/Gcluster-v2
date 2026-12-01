"""Global sequence comparisons, independent of structural signatures.
Unit-cost Levenshtein edit distance, normalized by the longer sequence.
Protein contexts use maximum-weight one-to-one matching within homolog families.
"""
from collections import defaultdict
from functools import lru_cache
import json

SEQUENCE_METHODS = {'nucleotide', 'protein', 'hybrid'}

@lru_cache(maxsize=4096)
def _edit(a,b):
    from rapidfuzz.distance import Levenshtein
    return Levenshtein.normalized_similarity(a,b)

def sequence_score(a,b):
    if a == b: return 1.0
    return _edit(*sorted((a,b)))

@lru_cache(maxsize=4096)
def tokens(signature):
    return tuple(tuple(x) for x in json.loads(signature)[3])

class RegionMetric:
    def __init__(self,db,method):
        self.db=db; self.method=method
        self.payload={}
    def key(self,rid):
        if rid in self.payload: return self.payload[rid]
        r=self.db.get('region',rid)
        sig=r['signature']
        if self.method=='nucleotide':
            key=r['seq'].upper()
            if not key: raise ValueError('Missing region nucleotide sequence: '+rid)
        elif self.method=='protein':
            groups=defaultdict(list)
            for f in self.db.region_features(rid):
                gene=self.db.get('gene',f['gene']); aa=gene['aa'].upper().rstrip('*')
                if aa: groups[f['family']].append(aa)
            key=tuple((family,tuple(sorted(aa))) for family,aa in sorted(groups.items()))
            if not key: raise ValueError('No protein sequences for region '+rid)
        elif self.method=='hybrid':
            nt=r['seq'].upper()
            if not nt: raise ValueError('Missing region nucleotide sequence: '+rid)
            key=(sig,nt)
        else: key=sig
        self.payload[rid]=key
        return key
    def compare(self,a,b):
        from gcluster.context.similarity import similarity
        if a==b:return 1.0
        if self.method=='nucleotide':return sequence_score(a,b)
        if self.method=='hybrid':
            return .5*similarity(tokens(a[0]),tokens(b[0]),'structure')+.5*sequence_score(a[1],b[1])
        if self.method=='protein':
            from scipy.optimize import linear_sum_assignment
            import numpy as np
            aa=dict(a); bb=dict(b); total=0.
            for f in aa.keys() & bb.keys():
                mat=np.array([[sequence_score(x,y) for y in bb[f]] for x in aa[f]])
                i,j=linear_sum_assignment(mat,maximize=True); total+=float(mat[i,j].sum())
            return 2*total/(sum(map(len,aa.values()))+sum(map(len,bb.values())))
        return similarity(tokens(a),tokens(b),self.method)

    def compare_representatives(self, rid_a, rid_b):
        """Compare two GCT representatives with boundary-aware flank evidence.

        A side truncated by a contig boundary is unknown beyond its observed genes.
        If either member has a truncated side, use a containment denominator on that
        side rather than penalizing the other region for genes that could not be seen.
        A side with no observed genes in either member is omitted from the comparison.
        """
        ra=self.db.get('region',rid_a); rb=self.db.get('region',rid_b)
        fa=list(self.db.region_features(rid_a)); fb=list(self.db.region_features(rid_b))
        left_a=[f for f in fa if int(f['position'])<0]
        right_a=[f for f in fa if int(f['position'])>0]
        left_b=[f for f in fb if int(f['position'])<0]
        right_b=[f for f in fb if int(f['position'])>0]
        sides=[
            (left_a,left_b,bool(ra['left_missing'] or rb['left_missing'])),
            (right_a,right_b,bool(ra['right_missing'] or rb['right_missing']))
        ]
        observed=[(a,b,incomplete) for a,b,incomplete in sides if a and b]
        shared_sides=len(observed)
        if not shared_sides:
            return 0.0,0

        def side_scores(a,b,incomplete,method):
            from collections import Counter
            from gcluster.context.similarity import lcs
            af=[(x['family'],int(x['strand'])) for x in a]
            bf=[(x['family'],int(x['strand'])) for x in b]
            ca=Counter(x[0] for x in af); cb=Counter(x[0] for x in bf)
            inter=sum((ca&cb).values()); na=sum(ca.values()); nb=sum(cb.values())
            min_n=min(na,nb); max_n=max(na,nb)
            containment=inter/min_n if min_n else 1.0
            dice=containment if incomplete else (2*inter/(na+nb) if na+nb else 1.0)
            jaccard=containment if incomplete else (inter/(na+nb-inter) if na+nb-inter else 1.0)
            set_a={x[0] for x in af}; set_b={x[0] for x in bf}
            set_inter=len(set_a&set_b)
            set_jaccard=(set_inter/min(len(set_a),len(set_b)) if incomplete and min(len(set_a),len(set_b))
                         else set_inter/len(set_a|set_b) if set_a or set_b else 1.0)
            coverage=(containment if incomplete else inter/max_n if max_n else 1.0)
            order_den=min(na,nb) if incomplete else (na+nb)/2
            order_family=lcs([x[0] for x in af],[x[0] for x in bf])/order_den if order_den else 1.0
            order_signed=lcs(af,bf)/order_den if order_den else 1.0
            ea=Counter(zip(af,af[1:])); eb=Counter(zip(bf,bf[1:]))
            edge_inter=sum((ea&eb).values()); edge_na=sum(ea.values()); edge_nb=sum(eb.values())
            edge_min=min(edge_na,edge_nb); edge_max=max(edge_na,edge_nb)
            adjacency=(edge_inter/edge_min if incomplete and edge_min else
                       1.0 if not edge_min else 2*edge_inter/(edge_na+edge_nb))
            if method in ('1','dice'): value=dice
            elif method=='2': value=jaccard
            elif method=='3': value=containment
            elif method=='4': value=coverage
            elif method=='5': value=set_jaccard
            elif method=='6': value=(dice+set_jaccard)/2
            elif method=='7': value=order_family
            elif method=='8': value=adjacency
            elif method=='9': value=order_signed
            elif method in ('structure','10'): value=.4*dice+.4*order_signed+.2*adjacency
            else: raise ValueError('Unknown structural similarity method: '+method)
            return value,min_n

        if self.method in SEQUENCE_METHODS:
            if self.method=='hybrid':
                structure=0.0; weight=0
                for aa,bb,incomplete in observed:
                    value,n=side_scores(aa,bb,incomplete,'structure')
                    structure+=value*n; weight+=n
                structure=structure/weight if weight else 0.0
                nt=sequence_score(self.key(rid_a)[1],self.key(rid_b)[1])
                return .5*structure+.5*nt,shared_sides
            # Protein and nucleotide scores remain sequence-level; partial boundary
            # status is reported in per-GCT output and all representatives are retained.
            return self.compare(self.key(rid_a),self.key(rid_b)),shared_sides

        weighted=0.0; total_weight=0
        for aa,bb,incomplete in observed:
            value,weight=side_scores(aa,bb,incomplete,self.method)
            weighted+=value*weight; total_weight+=weight
        return (weighted/total_weight if total_weight else 0.0),shared_sides

    def regions(self,a,b): return self.compare(self.key(a),self.key(b))
