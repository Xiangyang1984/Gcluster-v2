"""Context ordering and collapse grouping; no drawing or sequence mutation."""
import json, hashlib
from pathlib import Path
from collections import Counter, defaultdict
def display_groups(db,a,order,tree_order):
    regions=list(db.select('region','id genome target gct left_missing right_missing signature'))
    rank={r:i for i,r in enumerate(order)}; trank={g:i for i,g in enumerate(tree_order)}; freq=Counter(r[3] for r in regions)
    display_mode=getattr(a,'display_mode','auto') or 'auto'
    if display_mode in ('representatives','top'):
        by_gct=defaultdict(list)
        for rid,genome,target,gct,left_missing,right_missing,signature in regions:
            by_gct[(target,gct)].append((rid,genome))
        groups=[]
        for key,items in by_gct.items():
            ids=sorted(x[0] for x in items)
            groups.append((key,ids,items))
        if display_mode=='top':
            top_n=int(getattr(a,'display_top',20) or 20)
            if top_n<1: raise ValueError('--display-top must be >=1')
            groups=sorted(groups,key=lambda x:(-len(x[1]),x[0][0],x[0][1]))[:top_n]
        if a.sort=='phylogeny':
            raise ValueError('--display-mode representatives/top cannot be combined with --sort phylogeny; use --sort similarity, frequency or genome')
        if a.sort=='similarity':
            groups.sort(key=lambda x:(rank.get(x[1][0],10**12),x[0][0],x[0][1]))
        elif a.sort=='frequency' or display_mode=='top':
            groups.sort(key=lambda x:(-len(x[1]),x[0][0],x[0][1]))
        elif a.sort=='custom':
            if not a.custom_order: raise ValueError('--sort custom requires --custom-order')
            ids_order=[x.strip() for x in Path(a.custom_order).read_text().splitlines() if x.strip()]
            pos={rid:i for i,rid in enumerate(ids_order)}
            groups.sort(key=lambda x:(min((pos.get(r,10**12) for r in x[1]),default=10**12),x[0][1]))
        elif a.sort=='reference':
            from gcluster.context.sequence_similarity import RegionMetric
            rr=next((r for r in regions if r[0]==a.reference_region),None)
            if rr is None or rr[4] or rr[5]: raise ValueError('--reference-region must specify a complete region')
            metric=RegionMetric(db,a.similarity_method); ref=metric.key(a.reference_region)
            groups.sort(key=lambda x:(-metric.compare(ref,metric.key(x[1][0])),x[0][0],x[0][1]))
        else:
            groups.sort(key=lambda x:(x[1][0] if x[1] else '',x[0][0],x[0][1]))
        return [x[1] for x in groups]
    if display_mode=='all':
        a.collapse='none'
    if a.sort=='phylogeny':
        if not tree_order: raise ValueError('--sort phylogeny requires tree')
        regions.sort(key=lambda r:(trank[r[1]],r[2],r[0]))
    elif a.sort=='similarity': regions.sort(key=lambda r:rank.get(r[0],10**12))
    elif a.sort=='frequency': regions.sort(key=lambda r:(-freq[r[3]],r[3],r[0]))
    if a.sort=='custom':
        if not a.custom_order: raise ValueError('--sort custom requires --custom-order')
        ids=[x.strip() for x in Path(a.custom_order).read_text().splitlines() if x.strip()]; known={r[0] for r in regions}
        if len(ids)!=len(set(ids)) or set(ids)!=known: raise ValueError('Custom order must list every displayed region exactly once')
        pos={rid:i for i,rid in enumerate(ids)}; regions.sort(key=lambda r:pos[r[0]])
    if a.sort=='reference':
        from gcluster.context.sequence_similarity import RegionMetric
        rr=next((r for r in regions if r[0]==a.reference_region),None)
        if rr is None or rr[4] or rr[5]: raise ValueError('--reference-region must specify a complete region')
        metric=RegionMetric(db,a.similarity_method)
        ref=metric.key(rr[0]); regions.sort(key=lambda r:(r[2]!=rr[2] or bool(r[4] or r[5]),-metric.compare(ref,metric.key(r[0])) if r[2]==rr[2] and not (r[4] or r[5]) else 0,r[0]!=rr[0],r[0]))
    if a.collapse=='approximate':
        # complete linkage guarantees every within-cluster pair meets the cutoff.
        from gcluster.context.sequence_similarity import RegionMetric
        import numpy as np
        from scipy.cluster.hierarchy import linkage,fcluster
        by=defaultdict(list); assignment={}; metric=RegionMetric(db,a.similarity_method)
        for r in regions:
            if r[4] or r[5]: assignment[r[0]]=('partial',r[3],r[1] if a.sort=='phylogeny' else ''); continue
            by[(r[2],r[1] if a.sort=='phylogeny' else '')].append(r)
        for key,rs in by.items():
            sig=defaultdict(list)
            for r in rs: sig[metric.key(r[0])].append(r[0])
            signatures=sorted(sig); n=len(signatures)
            cap=min(a.max_similarity_types,getattr(a,'max_sequence_types',200)) if a.similarity_method in ('nucleotide','protein','hybrid') else a.max_similarity_types
            if n>cap: raise ValueError('Approximate collapse exceeds type cap; use exact structure or raise --max-similarity-types')
            seqs=signatures
            d=np.array([1-metric.compare(seqs[i],seqs[j]) for i in range(n) for j in range(i+1,n)])
            labels=fcluster(linkage(d,method='complete'),t=1-a.collapse_threshold+1e-12,criterion='distance') if n>1 else [1]*n
            for label,sg in zip(labels,signatures):
                for rid in sig[sg]: assignment[rid]=('approx',key,int(label))
        groups={}
        for r in regions: groups.setdefault(assignment[r[0]],[]).append(r[0])
        return list(groups.values())
    groups={}
    for r in regions:
        rid,g,t,gct,l,m,sig=r
        if a.collapse=='none': key=rid
        elif a.collapse=='structure': key=gct
        elif a.collapse=='composition': key=json.dumps([t,l,m,sorted(Counter(x[0] for x in json.loads(sig)[3]).items())])
        else: key=json.dumps([t,l,m,hashlib.sha256(db.get('region',rid)['seq'].encode()).hexdigest()])
        # Never collapse across tree leaves in phylogeny view.
        if a.sort=='phylogeny': key=(g,key)
        groups.setdefault(key,[]).append(rid)
    return list(groups.values())

