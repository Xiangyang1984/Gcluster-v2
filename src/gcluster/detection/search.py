from Bio import SeqIO
from Bio.Seq import Seq
from gcluster.core.common import tsv, read_tsv, fa_write, open_text, defaultdict
FIELDS='qseqid sseqid pident qlen slen length qstart qend sstart send evalue bitscore'.split()

def references(path,kind,table,groups):
    refs=[]; mapping={}; original=set(); targets={}
    if groups:
        targets={r['Reference_ID']:r['Target_ID'] for r in read_tsv(groups)}
    with open_text(path) as f:
        for i,r in enumerate(SeqIO.parse(f,'fasta'),1):
            if r.id in original: raise ValueError('Duplicate reference ID '+r.id)
            original.add(r.id); s=str(r.seq).upper().rstrip('*'); typ=kind
            if typ=='auto': typ='nt' if set(s)<=set('ACGTN') else 'protein'
            if typ=='nt':
                if len(s)%3: raise ValueError('Nucleotide reference must be a frame-1 CDS of length divisible by 3; use --query-type protein for proteins')
                s=str(Seq(s).translate(table=table)).rstrip('*')
            if not s or set(s)-set('ACDEFGHIKLMNPQRSTVWYBXZJUO') or '*' in s: raise ValueError('Invalid reference protein/CDS: '+r.id)
            if groups and r.id not in targets: raise ValueError('Missing target for '+r.id)
            ref=f'Q{i:06d}'; target=targets.get(r.id,'GOI');
            if not target or any(c in target for c in '\t\n\r'): raise ValueError('Invalid target name')
            refs.append((ref,s)); mapping[ref]=(r.id,target)
    if not refs: raise ValueError('No reference sequences')
    if groups and set(targets)!=original: raise ValueError('Target table does not match reference FASTA IDs')
    return refs,mapping

def parse_hit(l):
    q,s,pi,ql,sl,al,qs,qe,ss,se,ev,bits=l.rstrip('\n').split('\t'); ql,sl,qs,qe,ss,se=map(int,(ql,sl,qs,qe,ss,se));
    if min(ql,sl,qs,qe,ss,se)<1 or max(qs,qe)>ql or max(ss,se)>sl: raise ValueError('Invalid alignment coordinates')
    return q,s,float(pi),100*(abs(qs-qe)+1)/ql,100*(abs(ss-se)+1)/sl,float(ev),float(bits)

def search(db,ref_file,out,runner,a):
    refs,mp=references(ref_file,a.query_type,a.genetic_code,a.target_map)
    fa_write(out/'query.faa',refs); tsv(out/'reference_manifest.tsv',['reference','original','target'],((k,*v) for k,v in mp.items()))
    fa_write(out/'proteins.faa',db.select('gene','id aa',where=lambda r:bool(r['aa'])))
    raw=out/'raw_hits.tsv'; tools=[]
    if a.search_tool=='diamond':
        d=runner.exe('diamond'); runner.run([d,'makedb','--in',out/'proteins.faa','--db',out/'proteins','--threads',a.threads],'goi_db'); runner.run([d,'blastp','--query',out/'query.faa','--db',out/'proteins','--out',raw,'--outfmt','6',*FIELDS,'--evalue',a.evalue,'--max-target-seqs','0','--max-hsps','1','--threads',a.threads,'--sensitive'],'goi_search'); tools=['diamond']
    elif a.search_tool=='blastp':
        runner.run([runner.exe('makeblastdb'),'-in',out/'proteins.faa','-dbtype','prot','-out',out/'proteins'],'goi_db'); runner.run([runner.exe('blastp'),'-query',out/'query.faa','-db',out/'proteins','-out',raw,'-outfmt','6 '+' '.join(FIELDS),'-evalue',a.evalue,'-max_target_seqs',str(len(db.tables['gene'].offsets)),'-max_hsps','1','-num_threads',a.threads],'goi_search'); tools=['makeblastdb','blastp']
    elif a.search_tool=='exact':
        # deterministic test / exact allele mode, never silently selected
        lookup=defaultdict(list)
        for q,s in refs: lookup[s].append(q)
        with raw.open('w') as f:
            for g,s in db.select('gene','id aa',where=lambda r:bool(r['aa'])):
                for q in lookup.get(s,[]): f.write('\t'.join(map(str,(q,g,100,len(s),len(s),len(s),1,len(s),1,len(s),0,len(s)*2)))+'\n')
    best={}; metadata={}; hmmpass=None
    if a.hmm:
        if len(set(v[1] for v in mp.values()))!=1: raise ValueError('--hmm currently supports one target')
        runner.run([runner.exe('hmmsearch'),'--cpu',a.threads,'--noali','--tblout',out/'hmm_hits.tbl','-E',a.hmm_evalue,a.hmm,out/'proteins.faa'],'hmm'); tools.append('hmmsearch'); hmmpass={x.split()[0] for x in (out/'hmm_hits.tbl').read_text().splitlines() if x and not x.startswith('#')}
    with raw.open() as f:
        for l in f:
            q,g,pi,qc,sc,ev,bits=parse_hit(l); ref,target=mp[q]
            if pi<a.identity or ev>a.evalue: continue
            if g not in metadata:
                r=db.get('gene',g);
                if r is None: raise ValueError('Unknown hit gene '+g)
                metadata[g]=r['partial']
            if min(qc,sc)<a.partial_coverage: continue
            status='positive' if qc>=a.query_coverage and sc>=a.subject_coverage and not metadata[g] and (hmmpass is None or g in hmmpass) else 'uncertain'
            # valid hit outranks partial; then score, coverage, reference ID
            rank=(status=='positive',bits,min(qc,sc),pi,ref)
            key=(g,target)
            if key not in best or rank>best[key][0]: best[key]=(rank,(g,target,ref,pi,qc,sc,ev,bits,status))
    # Competition against explicitly supplied negative homologs: ambiguous rather than absent.
    negative={}
    if getattr(a,'negative_reference',None):
        if a.search_tool=='exact': raise ValueError('Competitive search requires diamond or blastp')
        if a.negative_score_ratio<=0: raise ValueError('negative-score-ratio must be positive')
        neg,_=references(a.negative_reference,'protein',a.genetic_code,None); fa_write(out/'negative_query.faa',neg); negraw=out/'negative_hits.tsv'
        if a.search_tool=='diamond':
            runner.run([runner.exe('diamond'),'blastp','--query',out/'negative_query.faa','--db',out/'proteins','--out',negraw,'--outfmt','6',*FIELDS,'--evalue',a.evalue,'--max-target-seqs','0','--max-hsps','1','--threads',a.threads,'--sensitive'],'negative_search')
        else:
            runner.run([runner.exe('blastp'),'-query',out/'negative_query.faa','-db',out/'proteins','-out',negraw,'-outfmt','6 '+' '.join(FIELDS),'-evalue',a.evalue,'-max_target_seqs',str(len(db.tables['gene'].offsets)),'-max_hsps','1','-num_threads',a.threads],'negative_search')
        for line in negraw.open():
            q,g,pi,qc,sc,ev,bits=parse_hit(line)
            if pi>=a.identity and min(qc,sc)>=a.partial_coverage and ev<=a.evalue: negative[g]=max(negative.get(g,0),bits)
    audit=[]; final=[]
    for (g,t),(_,row) in best.items():
        if g in negative and negative[g]>=row[7]*getattr(a,'negative_score_ratio',1):
            audit.append((g,t,row[7],negative[g],'uncertain')); row=(*row[:-1],'uncertain')
        final.append(row)
    tsv(out/'competitive_hits.tsv',['gene','target','positive_bitscore','negative_bitscore','status'],audit)
    db.extend('hit',final); db.commit()
    # optional translated genomic rescue: reports candidate loci, not counted as validated CDS
    rescue=[]
    if a.rescue:
        if a.search_tool=='exact': raise ValueError('--rescue cannot be combined with exact search')
        runner.exe('tblastn'); tools+=['tblastn','makeblastdb']
        targets=sorted(set(v[1] for v in mp.values())); positive={(db.get('gene',h['gene'])['genome'],h['target']) for h in db.positive_hits()}
        missing={(g,t) for g in db.valid_genomes() for t in targets if (g,t) not in positive}
        genomes={g for g,t in missing}
        if genomes:
            fa_write(out/'rescue_genomes.fna',((c,s) for c,g,s in db.select('contig','id genome seq') if g in genomes)); runner.run([runner.exe('makeblastdb'),'-in',out/'rescue_genomes.fna','-dbtype','nucl','-out',out/'rescue'],'rescue_db')
            cols='qseqid sseqid pident qlen qstart qend sstart send evalue bitscore'; runner.run([runner.exe('tblastn'),'-query',out/'query.faa','-db',out/'rescue','-out',out/'rescue_raw.tsv','-outfmt','6 '+cols,'-evalue',a.evalue,'-max_target_seqs',str(len(db.tables['contig'].offsets)),'-num_threads',a.threads],'rescue_search')
            for l in (out/'rescue_raw.tsv').open():
                q,c,pi,ql,qs,qe,ss,se,ev,bs=l.rstrip('\n').split('\t'); ref,t=mp[q]; g=db.get('contig',c)['genome']; cov=100*(abs(int(qs)-int(qe))+1)/int(ql)
                if (g,t) in missing and float(pi)>=a.identity and cov>=a.partial_coverage: rescue.append((g,t,c,ref,ss,se,pi,cov,ev,bs))
    if getattr(a,'erast_advisory',False):
        from gcluster.detection.erast import run_erast
        dest=run_erast(out,runner,a); seen=set(); evidence=[]
        for row in read_tsv(dest):
            q,g=row['reference'],row['gene']
            if q not in mp or db.get('gene',g) is None: raise ValueError('ERAST returned unknown identifier')
            key=(q,g)
            if key in seen: raise ValueError('Duplicate ERAST candidate')
            seen.add(key); ref,t=mp[q]; hit=db.get('hit',(g,t)); gene=db.get('gene',g)
            evidence.append((gene['genome'],g,t,ref,row.get('rank',''),row.get('score',''),hit['status'] if hit else 'advisory_only'))
        # Rankings have no universal calibrated score. Do not alter positive or negative calls.
        tsv(out/'erast_candidate_review.tsv',['genome','gene','target','reference','rank','score','alignment_status'],evidence)
    tsv(out/'rescue_candidates.tsv',['genome','target','contig','reference','start','end','identity','query_coverage','evalue','bitscore'],rescue)
    tsv(out/'all_GOI_hits.tsv',['gene','target','reference','identity','query_coverage','subject_coverage','evalue','bitscore','status'],db.select('hit',order='target gene'))
    return sorted(set(v[1] for v in mp.values())),rescue,tools
