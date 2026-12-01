from collections import defaultdict
from Bio.Seq import Seq
from gcluster.core.common import tsv, fa_write, defaultdict

def extract(db,a,out):
    hits=[{**dict(db.get('gene',h['gene'])), **{k:h[k] for k in ('target','bits','status')}} for h in db.positive_hits()]; hits.sort(key=lambda h:(h['genome'],h['target'],-h['bits'],h['id']))
    groups=defaultdict(list)
    for h in hits: groups[h['genome'],h['target']].append(h)
    ridn=0
    for key,hs in groups.items():
        if a.hit_mode=='unique' and len(hs)!=1: continue
        if a.hit_mode=='best': hs=hs[:1]
        for h in hs:
            ridn+=1; rid=f'R{ridn:08d}'; c=db.get('contig',h['contig']); seq=c['seq']; n=len(seq); circular=bool(c['circular']); sign=h['strand']
            genes=list(db.select('gene','id start end strand',order='start end id',contig=h['contig'])); anchor=next(i for i,g in enumerate(genes) if g['id']==h['id'])
            # orient coordinates relative to anchor 5-prime end; use shifted contig for circular windows
            base=h['start'] if sign==1 else n-h['end']; ae=h['end']-h['start']; oriented=[]
            for i,g in enumerate(genes):
                s,e=(g['start']-base,g['end']-base) if sign==1 else (n-g['end']-base,n-g['start']-base)
                if i!=anchor and circular:
                    # generate nearest candidates on both sides, choose at most once below
                    for shift in (-n,0,n): oriented.append((s+shift,e+shift,g['id'],g['strand']*sign))
                else: oriented.append((s,e,g['id'],g['strand']*sign))
            anchorrow=(0,ae,h['id'],1)
            # upstream/downstream classified by start with deterministic tie-break
            left=sorted([x for x in oriented if x[2]!=h['id'] and (x[0],x[2])<(0,h['id'])],key=lambda x:(x[0],x[2]),reverse=True)
            right=sorted([x for x in oriented if x[2]!=h['id'] and (x[0],x[2])>=(0,h['id'])],key=lambda x:(x[0],x[2]))
            if a.flank_bp is not None:
                up=a.upstream_bp if a.upstream_bp is not None else a.flank_bp; down=a.downstream_bp if a.downstream_bp is not None else a.flank_bp
                if circular and up+ae+down>n: raise ValueError('Requested circular window exceeds contig length: '+rid)
                lo=-up; hi=ae+down; lm=int(not circular and base+lo<0); rm=int(not circular and base+hi>n)
                if not circular: lo=max(lo,-base); hi=min(hi,n-base)
                selected=[x for x in left+right if x[0]<hi and x[1]>lo]; selected.sort(); seen=set(); selected=[x for x in selected if not (x[2] in seen or seen.add(x[2]))]; ll=[x for x in selected if (x[0],x[2])<(0,h['id'])]; rr=[x for x in selected if (x[0],x[2])>=(0,h['id'])]
            else:
                up=a.upstream_genes if a.upstream_genes is not None else a.flank_genes; down=a.downstream_genes if a.downstream_genes is not None else a.flank_genes
                if circular and up+down+1>len(genes):
                    # allocate closest candidates without duplicating genes
                    pass
                seen={h['id']}; ll=[]; rr=[]
                for x in left:
                    if len(ll)>=up: break
                    if x[2] not in seen: ll.append(x); seen.add(x[2])
                for x in right:
                    if len(rr)>=down: break
                    if x[2] not in seen: rr.append(x); seen.add(x[2])
                lm=up-len(ll); rm=down-len(rr); lo=min([0]+[x[0] for x in ll+rr]); hi=max([ae]+[x[1] for x in ll+rr]);
                if circular and hi-lo>n: raise ValueError('Circular window overlaps itself: '+rid)
            ll=sorted(ll); rr=sorted(rr); oriented_seq=seq if sign==1 else str(Seq(seq).reverse_complement()); start=base+lo; length=hi-lo
            regionseq=((oriented_seq*3)[n+(start%n):n+(start%n)+length] if circular else oriented_seq[start:base+hi])
            db.add('region',(rid,h['genome'],h['id'],h['target'],h['contig'],lm,rm,regionseq,'',''))
            db.extend('feature',((rid,x[2],pos,x[0],x[1],x[3],'') for pos,x in zip(range(-len(ll),len(rr)+1),ll+[anchorrow]+rr)))
    db.commit()
    tsv(out/'region_manifest.tsv',['region','genome','anchor','target','contig','left_missing','right_missing','length'],((*r[:7],len(r['seq'])) for r in db.rows('region')))
    fa_write(out/'region_sequences.fasta',db.select('region','id seq'))
