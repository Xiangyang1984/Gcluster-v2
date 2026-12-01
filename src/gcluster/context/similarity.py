from gcluster.core.common import tsv, json, hashlib, defaultdict, read_tsv
from collections import Counter
import math, random, statistics
from itertools import combinations

def dice(a,b):
    return 2*sum((a&b).values())/(sum(a.values())+sum(b.values())) if a or b else 1.0

def lcs(a,b):
    prev=[0]*(len(b)+1)
    for x in a:
        cur=[0]
        for j,y in enumerate(b,1): cur.append(prev[j-1]+1 if x==y else max(prev[j],cur[-1]))
        prev=cur
    return prev[-1]

def similarity(a,b,method):
    ca=Counter(x[0] for x in a); cb=Counter(x[0] for x in b); m=sum((ca&cb).values()); n=sum(ca.values()); k=sum(cb.values()); jac=len(ca.keys()&cb.keys())/len(ca.keys()|cb.keys()) if ca or cb else 1
    d=dice(ca,cb)
    if method in ('1','dice'): return d
    if method=='2': return m/(n+k-m) if n+k-m else 1
    if method=='3': return m/min(n,k) if min(n,k) else float(n==k)
    if method=='4': return m/max(n,k) if max(n,k) else 1
    if method=='5': return jac
    if method=='6': return (d+jac)/2
    # Anchor separates upstream and downstream; orientation and anchor role are part of tokens.
    def split(s):
        i=next(i for i,x in enumerate(s) if x[2]); return s[:i],s[i+1:]
    al,ar=split(a); bl,br=split(b)
    def order(signed):
        x,y,z,w=[list(v if signed else [t[0] for t in v]) for v in (al,bl,ar,br)]; den=sum(map(len,(x,y,z,w))); return 2*(lcs(x,y)+lcs(z,w))/den if den else 1
    adj=dice(Counter(zip(a,a[1:])),Counter(zip(b,b[1:])))
    if method=='7': return order(False)
    if method=='8': return adj
    if method=='9': return order(True)
    if method in ('structure','10'): return .4*d+.4*order(True)+.2*adj
    raise ValueError('Unknown structural similarity method: '+method)


def _analyse_representatives(db,out,a,method):
    """Exact pairwise comparison of one representative per GCT, including partial contexts."""
    import numpy as np
    from scipy.cluster.hierarchy import linkage, leaves_list, to_tree
    from gcluster.context.sequence_similarity import RegionMetric, SEQUENCE_METHODS
    out.mkdir(parents=True,exist_ok=True)
    metric=RegionMetric(db,method)
    by_target=defaultdict(lambda:defaultdict(list))
    for r in db.select('region','id target gct left_missing right_missing',order='id'):
        by_target[r['target']][r['gct']].append(r['id'])
    results=[]; bins=[]; orders=[]; types=[]; per_region=[]; tree_index=[]; representatives=[]
    for target,gct_map in sorted(by_target.items()):
        ranked_gcts=sorted(gct_map,key=lambda g:(-len(gct_map[g]),g))
        member_groups=[sorted(gct_map[g]) for g in ranked_gcts]
        reps=[rs[0] for rs in member_groups]
        k=len(reps); n=k; total=n*(n-1)//2
        complete=sum(1 for rid in reps if not any((db.get('region',rid)['left_missing'],db.get('region',rid)['right_missing'])))
        partial=n-complete
        cap=min(a.max_similarity_types,getattr(a,'max_sequence_types',200)) if method in SEQUENCE_METHODS else a.max_similarity_types
        exact=k<=cap
        if a.similarity_output=='full' and not exact:
            raise ValueError(f'Full representative similarity requested but {k} GCT representatives exceed exact cap {cap}; raise --max-similarity-types/--max-sequence-types')
        hist=Counter(); scores=Counter(); sums=0.; squares=0.; count=0
        row_sum=[0.0]*k; row_min=[1.0]*k; row_max=[0.0]*k; row_n=[0]*k; row_sides=[0]*k
        pair_scores={}
        def add(v,w=1):
            nonlocal sums,squares,count
            if not w:return
            v=round(max(0,min(1,float(v))),10)
            hist[min(9,int(v*10))]+=w; scores[v]+=w; sums+=v*w; squares+=v*v*w; count+=w
        if exact:
            d=np.empty(total,dtype=np.float64); idx=0
            for i in range(k):
                for j in range(i+1,k):
                    value,shared_sides=metric.compare_representatives(reps[i],reps[j])
                    value=round(max(0,min(1,float(value))),10)
                    d[idx]=1-value; idx+=1; add(value)
                    pair_scores[i,j]=value
                    for x in (i,j):
                        row_sum[x]+=value; row_min[x]=min(row_min[x],value); row_max[x]=max(row_max[x],value); row_n[x]+=1; row_sides[x]+=shared_sides
            if k>1:
                link=linkage(d,method='average'); cluster_order=leaves_list(link).tolist()
                root=to_tree(link); stack=[(root,None)]; pieces=[]
                while stack:
                    node,parent=stack.pop()
                    if isinstance(node,str): pieces.append(node); continue
                    branch=':'+str(max(0,parent-node.dist/2)) if parent is not None else ''
                    if node.is_leaf(): pieces.append(reps[node.id]+branch)
                    else: stack.extend([(')'+branch,None),(node.right,node.dist/2),(',',None),(node.left,node.dist/2),('(',None)])
                tree=''.join(pieces)+';'
            elif k==1:
                cluster_order=[0]; tree=reps[0]+';'
            else:
                cluster_order=[]; tree=''
            if tree:
                tree_name='context_tree_'+hashlib.sha256(target.encode()).hexdigest()[:10]+'.nwk'
                (out/tree_name).write_text(tree+'\n')
                tree_index.append((target,tree_name))
                tsv(out/tree_name.replace('.nwk','_members.tsv'),['representative','region'],((reps[i],rid) for i,rs in enumerate(member_groups) for rid in rs))
            # A matrix in representative space (186 x 186 in the supplied test project).
            if a.similarity_output=='full' or (a.similarity_output=='auto' and n<=a.max_matrix_regions):
                if n>a.max_matrix_regions:
                    raise ValueError('Representative matrix exceeds --max-matrix-regions; use --similarity-output summary or raise the cap')
                def val(i,j):
                    if i==j:return 1.0
                    if i>j:i,j=j,i
                    return pair_scores[i,j]
                tsv(out/('matrix_'+hashlib.sha256(target.encode()).hexdigest()[:10]+'.tsv'),
                    ['region',*reps],([reps[i]]+[f'{val(i,j):.6f}' for j in range(k)] for i in range(k)))
        else:
            if a.similarity_output=='full':
                raise ValueError('Full representative matrix requires exact comparisons; raise the comparison cap')
            rng=random.Random(a.seed); sample_n=min(a.similarity_samples,total)
            sampled_sides=[0]*k
            for _ in range(sample_n):
                i,j=sorted(rng.sample(range(k),2))
                value,shared_sides=metric.compare_representatives(reps[i],reps[j])
                value=round(max(0,min(1,float(value))),10); add(value)
                for x in (i,j):
                    row_sum[x]+=value; row_min[x]=min(row_min[x],value); row_max[x]=max(row_max[x],value); row_n[x]+=1; sampled_sides[x]+=shared_sides
            cluster_order=sorted(range(k),key=lambda i:(-(row_sum[i]/row_n[i] if row_n[i] else -1),ranked_gcts[i],reps[i]))
            tree=''
        means=[]
        for i,(gct,rep,rs) in enumerate(zip(ranked_gcts,reps,member_groups)):
            mean=row_sum[i]/row_n[i] if row_n[i] else ''
            mn=row_min[i] if row_n[i] else ''
            mx=row_max[i] if row_n[i] else ''
            shared=row_sides[i]/row_n[i] if exact and row_n[i] else sampled_sides[i]/row_n[i] if not exact and row_n[i] else ''
            region=db.get('region',rep)
            types.append((target,gct,rep,len(rs),max(0,n-1),max(0,n-1),mean,mn,mx,region['left_missing'],region['right_missing'],int(not (region['left_missing'] or region['right_missing'])),shared))
            means.append(mean if mean!='' else -1)
            for rid in rs:
                per_region.append((target,rid,gct,rep,len(rs),max(0,n-1),max(0,n-1),mean,mn,mx,'gct_representative_exact' if exact else 'gct_representative_sampled',shared))
            representatives.append((target,gct,rep,len(rs),region['left_missing'],region['right_missing'],int(not (region['left_missing'] or region['right_missing'])),mean,mn,mx,shared))
        # Mean similarity is the intuitive high-to-low order; cluster order remains selectable.
        if getattr(a,'similarity_order','mean')=='cluster':
            gct_order=cluster_order
            order_mode='average_linkage' if exact and k>1 else 'single_representative' if exact else 'sampled_mean_similarity'
        else:
            gct_order=sorted(range(k),key=lambda i:(-(row_sum[i]/row_n[i] if row_n[i] else -1),ranked_gcts[i],reps[i]))
            order_mode='mean_similarity_descending'
        for rank,i in enumerate(gct_order,1):
            rs=member_groups[i]
            # Put the chosen representative first so collapsed display uses the exact analyzed sequence.
            ordered_members=[reps[i]]+[rid for rid in rs if rid!=reps[i]]
            for rid in ordered_members:
                orders.append((target,rid,len(orders)+1,order_mode))
        for i in range(10):
            bins.append((target,i/10,(i+1)/10,hist[i],hist[i]/count if count else ''))
        def quantile(q):
            if not count:return ''
            target_q=q*(count-1); cum=0
            for value,w in sorted(scores.items()):
                cum+=w
                if cum>target_q:return value
        results.append((target,method,'representatives',n,complete,partial,complete,n,n*(n-1)//2,
                        'exact_representative_pairwise' if exact else 'sampled_representative_pairs',
                        count,sums/count if count else '',
                        math.sqrt(max(0,squares/count-(sums/count)**2)) if count else '',
                        min(scores) if scores else '',quantile(.25),quantile(.5),quantile(.75),max(scores) if scores else '',
                        *[sum(w for v,w in scores.items() if v>=x)/count if count else '' for x in (.90,.95,.99,1)]))
    tsv(out/'region_similarity_summary.tsv',
        ['target','method','similarity_scope','compared_items','complete_items','partial_items','complete_regions','unique_types','possible_pairs','mode','evaluated_pairs','mean','sd_population','min','q25','median','q75','max','fraction_ge90','fraction_ge95','fraction_ge99','fraction_100'],results)
    tsv(out/'region_similarity_distribution.tsv',['target','bin_low','bin_high','pairs','fraction'],bins)
    tsv(out/'region_similarity_order.tsv',['target','region','rank','mode'],orders)
    tsv(out/'region_similarity_per_region.tsv',['target','region','gct','representative','gct_members','compared_regions','compared_representatives','mean','min','max','mode','mean_shared_sides'],per_region)
    tsv(out/'region_similarity_per_type.tsv',['target','gct','representative','members','compared_regions','compared_representatives','mean','min','max','left_missing','right_missing','complete_context','mean_shared_sides'],types)
    tsv(out/'region_similarity_representatives.tsv',['target','gct','representative','regions','left_missing','right_missing','complete_context','mean_similarity','min_similarity','max_similarity','mean_shared_sides'],representatives)
    tsv(out/'context_tree_index.tsv',['target','tree'],tree_index)
    trees=dict(tree_index)
    tsv(out/'context_tree_status.tsv',['target','method','status','reason','tree'],
        ((r[0],method,'available' if r[0] in trees else 'unavailable',
          'exact pairwise comparison of one representative per GCT, including partial contexts' if r[0] in trees
          else 'sampled representative comparisons; no exact dendrogram' if r[7]=='sampled_representative_pairs'
          else 'no representative contexts',trees.get(r[0],'')) for r in results))
    return [r[1] for r in orders]



def _analyse(db,out,a,method):
    if getattr(a,'similarity_scope','representatives')=='representatives':
        return _analyse_representatives(db,out,a,method)
    return _analyse_complete(db,out,a,method)

def _analyse_complete(db,out,a,method):
    import numpy as np
    from scipy.cluster.hierarchy import linkage, leaves_list, to_tree
    from gcluster.context.sequence_similarity import RegionMetric, SEQUENCE_METHODS
    out.mkdir(parents=True,exist_ok=True); results=[]; bins=[]; orders=[]; types=[]; per_region=[]; tree_index=[]
    metric=RegionMetric(db,method)
    cap=min(a.max_similarity_types,getattr(a,'max_sequence_types',200)) if method in SEQUENCE_METHODS else a.max_similarity_types
    for t, in db.select('region','target',order='target',distinct=True):
        # compare complete regions only; partial regions retained in display but no false absence.
        groups=defaultdict(list)
        for rid,sig in db.select('region','id signature',target=t,where=lambda r:not (r['left_missing'] or r['right_missing'])): groups[metric.key(rid)].append(rid)
        sigs=sorted(groups); members=[groups[s] for s in sigs]; seqs=sigs; k=len(sigs); n=sum(map(len,members)); total=n*(n-1)//2
        hist=Counter(); scores=Counter(); sums=0.; squares=0.; count=0; exact=k<=cap
        def add(v,w):
            nonlocal sums,squares,count
            if not w: return
            v=round(max(0,min(1,v)),10); hist[min(9,int(v*10))]+=w; scores[v]+=w; sums+=v*w; squares+=v*v*w; count+=w
        if exact:
            row_sum=[len(rs)-1.0 for rs in members]; row_min=[1.0]*k; row_max=[1.0 if len(rs)>1 else 0.0 for rs in members]
            d=np.empty(k*(k-1)//2,dtype=np.float64); idx=0
            for i in range(k):
                add(1,len(members[i])*(len(members[i])-1)//2)
                for j in range(i+1,k):
                    v=metric.compare(seqs[i],seqs[j]); d[idx]=1-v; idx+=1; add(v,len(members[i])*len(members[j])); row_sum[i]+=v*len(members[j]); row_sum[j]+=v*len(members[i]); row_min[i]=min(row_min[i],v); row_min[j]=min(row_min[j],v); row_max[i]=max(row_max[i],v); row_max[j]=max(row_max[j],v)
            for i,rs in enumerate(members):
                types.append((t,db.get('region',rs[0])['gct'],rs[0],len(rs),n-1,row_sum[i]/(n-1) if n>1 else '',row_min[i] if n>1 else '',row_max[i] if n>1 else ''))
                for rid in rs: per_region.append((t,rid,n-1,row_sum[i]/(n-1) if n>1 else '',row_min[i] if n>1 else '',row_max[i] if n>1 else '','exact_weighted'))
            order=list(range(k)); tree=''
            if k>1:
                link=linkage(d,method='average'); order=leaves_list(link).tolist()
                root=to_tree(link); stack=[(root,None)]; pieces=[]
                while stack:
                    node,parent=stack.pop()
                    if isinstance(node,str): pieces.append(node); continue
                    branch=':'+str(max(0,parent-node.dist/2)) if parent is not None else ''
                    if node.is_leaf(): pieces.append(members[node.id][0]+branch)
                    else: stack.extend([(')'+branch,None),(node.right,node.dist/2),(',',None),(node.left,node.dist/2),('(',None)])
                tree=''.join(pieces)+';'
            elif k==1: tree=members[0][0]+';'
            if tree:
                tree_name='context_tree_'+hashlib.sha256(t.encode()).hexdigest()[:10]+'.nwk'
                (out/tree_name).write_text(tree+'\n')
                tree_index.append((t,tree_name))
                tsv(out/tree_name.replace('.nwk','_members.tsv'),['representative','region'],((rs[0],rid) for rs in members for rid in rs))
            if a.similarity_output=='full' or (a.similarity_output=='auto' and n<=a.max_matrix_regions):
                if n>a.max_matrix_regions: raise ValueError('Matrix exceeds --max-matrix-regions; use summary or raise cap explicitly')
                ix={r:i for i,rs in enumerate(members) for r in rs}; rr=sorted(ix)
                def val(i,j):
                    if i==j:return 1
                    if i>j:i,j=j,i
                    return 1-d[k*i-i*(i+1)//2+j-i-1]
                tsv(out/('matrix_'+hashlib.sha256(t.encode()).hexdigest()[:10]+'.tsv'),['region',*rr],([r]+[f'{val(ix[r],ix[s]):.6f}' for s in rr] for r in rr))
        else:
            if a.similarity_output=='full': raise ValueError('Full similarity requested but unique types exceed cap')
            # uniform random region pairs, without replacement per pair (pairs can repeat across samples)
            rng=random.Random(a.seed); ix=[i for i,rs in enumerate(members) for _ in rs]; region_ids=[r for rs in members for r in rs]
            # Approximate order: assign each signature to its closest frequent pivot, then sort by score.
            pivots=sorted(range(k),key=lambda i:(-len(members[i]),sigs[i]))[:min(16,k)]
            def pivot_key(i):
                scores=[metric.compare(seqs[i],seqs[p]) for p in pivots]; b=max(range(len(scores)),key=lambda j:(scores[j],-j)); return b,-scores[b],sigs[i]
            order=sorted(range(k),key=pivot_key); sampled=defaultdict(lambda:[0,0.,1.,0.])
            sample_cap=min(a.similarity_samples, getattr(a,'sequence_samples',2000)) if method in SEQUENCE_METHODS else a.similarity_samples
            for _ in range(min(sample_cap,total)):
                i,j=rng.sample(range(n),2); v=metric.compare(seqs[ix[i]],seqs[ix[j]]); add(v,1)
                for rid in (region_ids[i],region_ids[j]):
                    z=sampled[rid]; z[0]+=1; z[1]+=v; z[2]=min(z[2],v); z[3]=max(z[3],v)
            for rid in region_ids:
                z=sampled[rid]; per_region.append((t,rid,z[0],z[1]/z[0] if z[0] else '',z[2] if z[0] else '',z[3] if z[0] else '','sampled_pair_observations'))
        def quantile(q):
            if not count:return ''
            target=q*(count-1); cum=0
            for v,w in sorted(scores.items()):
                cum+=w
                if cum>target:return v
        results.append((t,method,n,k,total,'exact_weighted' if exact else 'sampled_with_replacement',count,sums/count if count else '',math.sqrt(max(0,squares/count-(sums/count)**2)) if count else '',min(scores) if scores else '',quantile(.25),quantile(.5),quantile(.75),max(scores) if scores else '',*[sum(w for v,w in scores.items() if v>=x)/count if count else '' for x in (.90,.95,.99,1)]))
        for i in range(10): bins.append((t,i/10,(i+1)/10,hist[i],hist[i]/count if count else ''))
        for i in order:
            for r in members[i]: orders.append((t,r,len(orders)+1,'average_linkage' if exact else 'pivot_similarity_approx'))
        for rid, in db.select('region','id',target=t,where=lambda r:r['left_missing'] or r['right_missing']): orders.append((t,rid,len(orders)+1,'partial_uncompared'))
    tsv(out/'region_similarity_summary.tsv',['target','method','complete_regions','unique_types','possible_pairs','mode','evaluated_pairs','mean','sd_population','min','q25','median','q75','max','fraction_ge90','fraction_ge95','fraction_ge99','fraction_100'],results)
    tsv(out/'region_similarity_distribution.tsv',['target','bin_low','bin_high','pairs','fraction'],bins); tsv(out/'region_similarity_order.tsv',['target','region','rank','mode'],orders)
    tsv(out/'region_similarity_per_region.tsv',['target','region','compared_regions','mean','min','max','mode'],per_region)
    tsv(out/'region_similarity_per_type.tsv',['target','gct','representative','members','compared_regions','mean','min','max'],types)
    tsv(out/'context_tree_index.tsv',['target','tree'],tree_index)
    trees=dict(tree_index)
    tsv(out/'context_tree_status.tsv',['target','method','status','reason','tree'],((r[0],method,'available' if r[0] in trees else 'unavailable','exact average linkage' if r[0] in trees else 'no complete regions' if not r[2] else 'exact comparison cap exceeded; approximate order only',trees.get(r[0],'')) for r in results))
    return [r[1] for r in orders]

SIM_FIELDS=('similarity_method','similarity_output','max_similarity_types','max_matrix_regions','similarity_samples','seed','similarity_statistics','max_sequence_types','sequence_samples','similarity_scope','similarity_order')
SIM_DEFAULTS={'similarity_statistics':'composition,structure','max_sequence_types':200,'sequence_samples':2000,'similarity_scope':'representatives','similarity_order':'mean'}

def similarity_analysis(db,out,a):
    from gcluster.core.common import dump
    method=a.similarity_method
    chosen=getattr(a,'similarity_statistics','composition,structure')
    modes=[] if chosen=='selected' else ['dice' if m=='composition' else m for m in chosen.split(',')]
    if chosen=='all': modes=['dice','structure','nucleotide','protein','hybrid']
    canonical=lambda m: {'1':'dice','10':'structure'}.get(m,m)
    order=_analyse(db,out,a,method)
    paths=[(method,out)]
    for m in dict.fromkeys(modes):
        if canonical(m)!=canonical(method):
            dest=out/'metrics'/m; _analyse(db,dest,a,m); paths.append((m,dest))
    tsv(out/'metric_index.tsv',['method','directory','used_for_sort'],((m,str(p.relative_to(out)),int(i==0)) for i,(m,p) in enumerate(paths)))
    all_rows=[r for _,p in paths for r in read_tsv(p/'region_similarity_summary.tsv')]
    fields=['target','method','similarity_scope','compared_items','complete_items','partial_items',
            'complete_regions','unique_types','possible_pairs','mode','evaluated_pairs','mean','sd_population',
            'min','q25','median','q75','max','fraction_ge90','fraction_ge95','fraction_ge99','fraction_100']
    tsv(out/'all_metrics_summary.tsv',fields,([r.get(k,'') for k in fields] for r in all_rows))
    dump(out/'similarity_settings.json',{k:getattr(a,k,SIM_DEFAULTS.get(k)) for k in SIM_FIELDS})
    return order
