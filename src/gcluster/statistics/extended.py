"""Additional file-only, target-stratified context summaries."""
from gcluster.core.common import tsv, read_tsv, defaultdict
from collections import Counter
import statistics, math, random

def extended_stats(db,out,a):
    fam=defaultdict(Counter); positions=defaultdict(list); genomes=defaultdict(set); den=Counter(); target_genomes=defaultdict(set); co=Counter(); gcts=defaultdict(Counter); regions=defaultdict(list); sparse=[]
    for r in db.select('region','id genome target gct left_missing right_missing'):
        rid,g,t,gct,l,m=r
        if l or m: continue
        den[t]+=1; target_genomes[t].add(g); gcts[t][gct]+=1
        fs=list(db.region_features(rid)); sparse.extend((t,rid,g,f,n) for f,n in sorted(Counter(x['family'] for x in fs).items())); families={f['family'] for f in fs}; regions[t].append((gct,families))
        for f in fs:
            key=t,f['family']; p=f['position']; fam[key]['copies']+=1; fam[key]['plus']+=f['strand']==1; positions[key].append(p)
        for f in families:
            key=t,f; fam[key]['regions']+=1; genomes[key].add(g)
            ps=[x['position'] for x in fs if x['family']==f]; fam[key]['upstream']+=any(p<0 for p in ps); fam[key]['downstream']+=any(p>0 for p in ps)
        # pair counts are restricted to flanking families (anchor occurrence itself excluded)
        from itertools import combinations
        for f1,f2 in combinations(sorted({f['family'] for f in fs if f['position']!=0}),2): co[t,f1,f2]+=1
    def cls(p): return 'strict_core' if p==1 else 'soft_core' if p>=.95 else 'shell' if p>=.15 else 'cloud'
    tsv(out/'family_extended_statistics.tsv',['target','family','complete_regions','regions_present','region_frequency','genomes_with_complete_context','genomes_present','genome_frequency','copies','median_position','upstream_regions','downstream_regions','positive_strand_fraction','frequency_class'],((t,f,den[t],c['regions'],c['regions']/den[t],len(target_genomes[t]),len(genomes[t,f]),len(genomes[t,f])/len(target_genomes[t]),c['copies'],statistics.median(positions[t,f]),c['upstream'],c['downstream'],c['plus']/c['copies'],cls(c['regions']/den[t])) for (t,f),c in sorted(fam.items())))
    tsv(out/'family_cooccurrence.tsv',['target','family_a','family_b','regions','frequency'],((t,f1,f2,n,n/den[t]) for (t,f1,f2),n in sorted(co.items())))
    tsv(out/'region_family_copy_number.tsv',['target','region','genome','family','copy_number'],sparse)
    tsv(out/'region_family_presence_absence.tsv',['target','region','genome','family','present'],((t,r,g,f,1) for t,r,g,f,n in sparse))
    # Both are sparse matrices: absent entries are zero only for complete regions listed in region_manifest.
    # weighted GCT summary, complete contexts only
    tsv(out.parent/'07_Context_Types'/'GCT_frequency.tsv',['target','gct','rank','complete_regions','frequency'],((t,g,i,n,n/den[t]) for t,counts in sorted(gcts.items()) for i,(g,n) in enumerate(sorted(counts.items(),key=lambda x:(-x[1],x[0])),1)))
    def accumulate():
        for t,rs in sorted(regions.items()):
            # deterministic sample order, descriptive not extrapolation
            order=list(rs); random.Random(a.seed).shuffle(order); families=set(); types=set(); step=max(1,len(order)//100)
            for i,(g,fs) in enumerate(order,1):
                families.update(fs); types.add(g)
                if i==1 or i%step==0 or i==len(order): yield t,i,len(families),len(types)
    tsv(out/'context_accumulation.tsv',['target','regions','unique_families','unique_GCTs'],accumulate())
    # metadata is explicitly supplied, no inferred taxonomy or habitat
    meta={}
    if getattr(a,'metadata',None):
        for r in read_tsv(a.metadata):
            if 'name' not in r: raise ValueError('Metadata requires name column')
            if r['name'] in meta: raise ValueError('Duplicate metadata name '+r['name'])
            meta[r['name']]=r
    if meta:
        counts=defaultdict(Counter); known={r['name'] for r in db.rows('genome')}
        if set(meta)-known: raise ValueError('Metadata contains unknown genome names')
        for r in read_tsv(out.parent/'02_Interested_Gene'/'GOI_distribution.tsv'):
            for field in ('taxonomy','habitat'):
                group=meta.get(r['name'],{}).get(field,'') or 'unclassified'; counts[field,group,r['target']][r['status']]+=1
        tsv(out/'stratified_GOI_distribution.tsv',['dimension','group','target','positive','not_detected','uncertain','failed','prevalence_determinate'],((f,g,t,c['positive'],c['not_detected'],c['uncertain'],c['failed'],c['positive']/(c['positive']+c['not_detected']) if c['positive']+c['not_detected'] else '') for (f,g,t),c in sorted(counts.items())))

        context_counts=defaultdict(Counter)
        for r in db.select('region','genome target gct left_missing right_missing'):
            g,t,gct,l,m=r
            if l or m: continue
            name=db.get('genome',g)['name']
            for field in ('taxonomy','habitat'):
                group=meta.get(name,{}).get(field,'') or 'unclassified'; context_counts[field,group,t][gct]+=1
        tsv(out/'stratified_GCT_distribution.tsv',['dimension','group','target','gct','regions','complete_regions','frequency'],((f,g,t,gct,n,sum(c.values()),n/sum(c.values())) for (f,g,t),c in sorted(context_counts.items()) for gct,n in sorted(c.items())))
