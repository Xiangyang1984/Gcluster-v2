from gcluster.core.common import tsv, fa_write, json, hashlib, defaultdict
from collections import Counter
import math, random, statistics
from itertools import combinations

def type_and_stats(db,out,targets,rescue,a):
    out.mkdir(exist_ok=True); allg=list(db.select('genome','id name status')); h=defaultdict(Counter)
    for hit in db.rows('hit'): h[db.get('gene',hit['gene'])['genome'],hit['target']][hit['status']]+=1
    rescue_set={(r[0],r[1]) for r in rescue}; distribution=[]; summaries=[]
    for t in targets:
        ct=Counter(); copies=0
        for g,name,st in allg:
            c=h[g,t]; state='failed' if st!='valid' else 'positive' if c['positive'] else 'uncertain' if c['uncertain'] or (g,t) in rescue_set else 'not_detected'; ct[state]+=1; copies+=c['positive']; ct['single_copy']+=c['positive']==1; ct['multi_copy']+=c['positive']>1
            distribution.append((g,name,t,state,c['positive'],c['uncertain'],int((g,t) in rescue_set)))
        n=ct['positive']+ct['not_detected']; summaries.append((t,len(allg),len(allg)-ct['failed'],ct['positive'],ct['not_detected'],ct['uncertain'],ct['failed'],ct['positive']/n if n else '',copies,ct['single_copy'],ct['multi_copy']))
    tsv((out.parent/'02_Interested_Gene')/'GOI_distribution.tsv',['genome','name','target','status','positive_copies','uncertain_copies','rescue_candidate'],distribution)
    tsv((out.parent/'02_Interested_Gene')/'GOI_distribution_summary.tsv',['target','total_genomes','valid_genomes','positive','not_detected','uncertain','failed','prevalence_among_determinate','positive_copies','single_copy','multi_copy'],summaries)
    fa_write((out.parent/'02_Interested_Gene')/'GOI_protein.faa',db.positive_genes('aa')); fa_write((out.parent/'02_Interested_Gene')/'GOI_nucleotide.fna',db.positive_genes('nt'))
    # signature always includes completeness and target; never equates partial and complete
    seqs={}; grouped=defaultdict(list); per_family=defaultdict(Counter); per_position=Counter(); eligible=Counter(); adj=Counter(); rg={}
    for r in db.select('region','id genome target left_missing right_missing anchor'):
        rid,g,t,l,m,anchor=r; rg[rid]=(g,t,l,m); feats=list(db.select('feature','family strand position gene',order='position',region=rid)); seq=tuple((x[0],x[1],x[2]==0) for x in feats); seqs[rid]=seq
        sig=json.dumps([t,l,m,seq],separators=(',',':')); key='GCT_'+hashlib.sha256(sig.encode()).hexdigest()[:20]; grouped[key].append(rid); db.update('region',rid,signature=sig,gct=key)
        if l or m: continue
        eligible[t]+=1; counts=Counter(x[0] for x in seq)
        for fam,n in counts.items(): per_family[t,fam]['regions']+=1; per_family[t,fam]['copies']+=n
        for fam,st,pos,gene in feats: per_position[t,fam,pos,st]+=1
        for edge in set(zip(seq,seq[1:])): adj[t,edge]+=1
    db.commit(); tsv((out.parent/'07_Context_Types')/'GCT_members.tsv',['gct','region','genome','target'],((k,r,rg[r][0],rg[r][1]) for k,rs in sorted(grouped.items()) for r in rs))
    tsv((out.parent/'07_Context_Types')/'GCT_statistics.tsv',['gct','target','regions','genomes','representative','left_missing','right_missing'],((k,rg[rs[0]][1],len(rs),len({rg[r][0] for r in rs}),rs[0],rg[rs[0]][2],rg[rs[0]][3]) for k,rs in sorted(grouped.items(),key=lambda x:(-len(x[1]),x[0]))))
    tsv((out.parent/'07_Context_Types')/'GCT_signatures.tsv',['gct','signature'],db.select('region','gct signature',order='gct',distinct=True))
    tsv(out/'family_statistics.tsv',['target','family','regions','copies','complete_regions','frequency'],((t,f,c['regions'],c['copies'],eligible[t],c['regions']/eligible[t]) for (t,f),c in sorted(per_family.items())))
    tsv(out/'family_position_statistics.tsv',['target','family','position','strand','regions','complete_regions','frequency'],((t,f,p,s,n,eligible[t],n/eligible[t]) for (t,f,p,s),n in sorted(per_position.items())))
    tsv(out/'adjacency_network.tsv',['target','left','right','regions','frequency'],((t,json.dumps(e[0]),json.dumps(e[1]),n,n/eligible[t]) for (t,e),n in sorted(adj.items())))
    diversity=[]
    for t in targets:
        c=[len(rs) for rs in grouped.values() if rg[rs[0]][1]==t and not any(rg[rs[0]][2:])]; n=sum(c); ps=[v/n for v in c] if n else []; diversity.append((t,n,sum(1 for v in rg.values() if v[1]==t and any(v[2:])),len(c),-sum(p*math.log(p) for p in ps) if n else '',1-sum(p*p for p in ps) if n else ''))
    tsv(out/'context_diversity.tsv',['target','complete_regions','partial_regions','complete_types','shannon','simpson_1_minus_D'],diversity)
    tsv((out.parent/'03_Genomic_Context')/'region_features.tsv',['region','gene','position','start_relative_0based','end_exclusive','strand','family'],db.select('feature',order='region position'))
    return seqs,rg,grouped

