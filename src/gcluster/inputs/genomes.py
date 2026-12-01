import re, shutil
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from Bio import SeqIO
from Bio.Seq import Seq
from gcluster.core.common import read_tsv, fa_write, open_text, sha, shutil, Path, tsv
from gcluster.core.store import Store

def connect(path): return Store(path)

def detect(p):
    with open_text(p, encoding='utf-8-sig') as f:
        for l in f:
            l=l.rstrip('\r\n')
            if l.strip():
                return ('fasta' if l.startswith('>') else
                        'genbank' if re.match(r'^LOCUS\s+',l) else
                        'gff' if re.match(r'^##gff-version\s+3(?:\s|$)',l) else None)
    return None

def name_for(p): return re.sub(r'(?i)\.(fasta|fa|fna|gbk|gbff|gb|genbank|gff|gff3)$','',re.sub(r'(?i)\.gz$','',p.name))

def prepare_one(task, audit=None):
    gid,p,work,runner,mode,table,include_rna,*options=task
    policy=options[0] if options else 'auto'
    if policy not in ('auto','prodigal','fill-missing'): raise ValueError('Invalid annotation mode: '+policy)
    if audit is None: audit={}
    audit.update(genome=gid, input_format='', annotation_mode=policy, effective_strategy='', prodigal_mode=mode, contigs=0, contigs_with_input_cds=0, input_cds=0, retained_cds=0, predicted_contigs=0, predicted_cds=0)
    fmt=detect(p); audit['input_format']=fmt or 'unknown'
    if not fmt: raise ValueError('not FASTA/GenBank/GFF3 with embedded FASTA')
    wd=work/gid; wd.mkdir(); contigs=[]; genes=[]; need=[]
    with open_text(p, encoding='utf-8-sig') as f:
        from gcluster.inputs.gff import records as gff_records
        for i,rec in enumerate(gff_records(f) if fmt=='gff' else SeqIO.parse(f,fmt),1):
            cid=f'{gid}_C{i:05d}'; seq=str(rec.seq).upper()
            if not seq or set(seq)-set('ACGTRYSWKMBDHVN'): raise ValueError(f'invalid nucleotide sequence: {rec.id}')
            circ=int(rec.annotations.get('topology','').lower()=='circular'); contigs.append((cid,gid,rec.id,seq,circ))
            cds=[x for x in rec.features if x.type=='CDS'] if fmt in ('genbank','gff') else []
            audit['contigs']+=1
            audit['input_cds']+=len(cds)
            audit['contigs_with_input_cds']+=bool(cds)
            if not cds: need.append((cid,seq))
            if policy=='prodigal': cds=[]  # never mix original and newly predicted CDS
            rnas=[x for x in rec.features if x.type in ('tRNA','rRNA','ncRNA','tmRNA','misc_RNA')]
            for ft in cds+(rnas if include_rna else []):
                if ft.location is None: continue
                q=ft.qualifiers; strand=ft.location.strand; start=int(ft.location.start); end=int(ft.location.end)
                if strand not in (1,-1) or start<0 or end>len(seq) or start==end: continue
                # compound CDSs spanning origin or interrupted CDS: retained as flagged, not drawn as contiguous anchor
                compound=len(ft.location.parts)>1
                if ft.type!='CDS':
                    genes.append((gid,cid,start,end,strand,q.get('locus_tag',[''])[0],q.get('product',[ft.type])[0],str(ft.extract(rec.seq)).upper(),'',int(compound),'RNA',q.get('gene',[''])[0]))
                    continue
                nt=str(ft.extract(rec.seq)).upper(); frame=int(q.get('codon_start',['1'])[0])-1; nt=nt[frame:]
                aa=q.get('translation',[''])[0].replace(' ','').replace('\n','').rstrip('*')
                if not aa and 'pseudo' not in q and 'pseudogene' not in q:
                    aa=str(Seq(nt[:len(nt)//3*3]).translate(table=int(q.get('transl_table',[table])[0]))).rstrip('*')
                partial=int(compound or 'pseudo' in q or 'pseudogene' in q or '*' in aa or not aa or type(ft.location.start).__name__!='ExactPosition' or type(ft.location.end).__name__!='ExactPosition')
                genes.append((gid,cid,start,end,strand,q.get('locus_tag',q.get('protein_id',['']))[0],q.get('product',[''])[0],nt,aa.replace('*','X'),partial,'pseudo' if 'pseudo' in q or 'pseudogene' in q else 'CDS',q.get('gene',[''])[0]))
    if not contigs: raise ValueError('empty genome')
    # Decide at FILE/genome level, not per contig. A CDS-free contig in an
    # annotated assembly is not evidence that it needs a second annotation.
    audit['retained_cds']=sum(g[10]!='RNA' for g in genes)
    if policy=='prodigal' or not audit['input_cds']:
        need=[(c[0],c[3]) for c in contigs]
        audit['effective_strategy']='prodigal_all'
    elif policy=='auto':
        need=[]
        audit['effective_strategy']='existing_annotation'
    else:
        audit['effective_strategy']='fill_missing' if need else 'existing_annotation'
    audit['predicted_contigs']=len(need)
    fa_write(wd/'genome.fna',((x[0],x[3]) for x in contigs))
    if need:
        fa_write(wd/'unannotated.fna',need)
        runner.run([runner.exe('prodigal'),'-i',wd/'unannotated.fna','-f','gff','-o',wd/'prodigal.gff','-p',mode,'-g',table,'-q'],gid+'_prodigal')
        seqs=dict(need)
        for l in (wd/'prodigal.gff').read_text().splitlines():
            if not l or l.startswith('#'): continue
            c,_,typ,s,e,_,st,phase,attrs=l.split('\t');
            if typ!='CDS': continue
            s,e=int(s)-1,int(e); strand=1 if st=='+' else -1; nt=Seq(seqs[c][s:e]); nt=nt if strand==1 else nt.reverse_complement(); nt=str(nt); aa=str(Seq(nt[:len(nt)//3*3]).translate(table=table)).rstrip('*'); partial=int('partial=00' not in attrs or '*' in aa)
            if not partial:
                try: aa=str(Seq(nt).translate(table=table,cds=True))
                except Exception: partial=1
            genes.append((gid,c,s,e,strand,'','hypothetical protein',nt,aa.replace('*','X'),partial,'CDS',''))
            audit['predicted_cds']+=1
    if not genes: raise ValueError('no CDS predicted or annotated')
    genes.sort(key=lambda x:(x[1],x[2],x[3],x[4],x[5])); result=[]
    for i,g in enumerate(genes,1): result.append((f'{gid}_P{i:07d}',*g))
    if not any(g[9] for g in result): raise ValueError('no translated CDS')
    return contigs,result

def prepare(db,paths,work,runner,args):
    work.mkdir(); tasks=[]; audit_rows=[]
    for i,p in enumerate(paths,1):
        gid=f'G{i:07d}'; db.add('genome',(gid,name_for(p),str(p),sha(p),'pending','')); tasks.append((gid,p,work,runner,args.prodigal_mode,args.genetic_code,getattr(args,'include_rna',False),getattr(args,'annotation_mode','auto')))
    db.commit()
    def safe(t):
        audit={}
        try: return prepare_one(t,audit),'',audit
        except Exception as e: return None,str(e),audit
    with ThreadPoolExecutor(max_workers=min(args.threads,16)) as pool:
        # bounded batches to avoid keeping all genomes in RAM
        for k in range(0,len(tasks),max(1,min(args.threads,16))):
            chunk=tasks[k:k+min(args.threads,16)]
            for t,(res,err,audit) in zip(chunk,pool.map(safe,chunk)):
                gid=t[0]
                if res:
                    cs,gs=res; db.extend('contig',cs); db.extend('gene',gs)
                status='valid' if res else 'failed'
                db.update('genome',gid,status=status,note=err); db.commit()
                audit.update(status=status,note=err); audit_rows.append(audit)
    fields=['genome','input_format','annotation_mode','effective_strategy','prodigal_mode','contigs','contigs_with_input_cds','input_cds','retained_cds','predicted_contigs','predicted_cds','status','note']
    tsv(work.parent/'annotation_provenance.tsv',fields,([r.get(k,'') for k in fields] for r in audit_rows))
    if not db.valid_genomes(): raise RuntimeError('All genomes failed; inspect genome_manifest.tsv or logs')

def db_fetch(fetch,accessions,dest,root=None):
    # pubTreeServer/localObtain fetch.txt: third field is relative data/accession/name, .gz on disk
    root=Path(root or Path(fetch).parent).resolve(); wanted=set(accessions); found={}; dest.mkdir(parents=True,exist_ok=True)
    with open(fetch,encoding='utf-8') as f:
        for line in f:
            parts=line.rstrip('\r\n').split('\t');
            if len(parts)<3: continue
            rel=Path(parts[2]); ids=[x for x in rel.parts if re.fullmatch(r'GC[AF]_\d+\.\d+',x)]
            if len(ids)!=1 or ids[0] not in wanted: continue
            acc=ids[0]; p=(root/rel).resolve(); p=p if p.is_file() else Path(str(p)+'.gz').resolve()
            if root not in p.parents or not p.is_file(): raise ValueError('Invalid DB path for '+acc)
            if acc in found and found[acc]!=p: raise ValueError('Ambiguous accession '+acc)
            found[acc]=p
    missing=wanted-found.keys()
    if missing: raise ValueError('Exact accessions not found: '+', '.join(sorted(missing)[:20]))
    out=[]
    for a,p in sorted(found.items()):
        dst=dest/(a+('.gz' if str(p).endswith('.gz') else '')); shutil.copyfile(p,dst); out.append(dst)
    return out

def taxon_accessions(cfg,taxon):
    # Explicit administrator-provided TSV index (assembly, scientific_name, lineage).
    index=cfg.get('GENOMICDB_TAXON_INDEX')
    if not index:
        summary=cfg.get('GENOMICDB_ASSEMBLY_SUMMARY')
        if not summary: raise ValueError('Configure GENOMICDB_TAXON_INDEX or GENOMICDB_ASSEMBLY_SUMMARY')
        name=taxon.strip().casefold(); found=[]
        with open_text(summary) as f:
            for line in f:
                if line.startswith('#'): continue
                cells=line.rstrip('\n').split('\t')
                if len(cells)>7 and re.fullmatch(r'GC[AF]_\d+\.\d+',cells[0]):
                    org=cells[7].casefold(); genus=org.split()[0] if org.split() else ''
                    if name in (org,genus): found.append(cells[0])
        return sorted(set(found))
    name=taxon.strip().casefold(); result=set()
    for r in read_tsv(index):
        terms=[r['scientific_name'],*r.get('lineage','').split(';')]
        if any(x.strip().casefold()==name for x in terms): result.add(r['assembly'])
    return sorted(result)


def available_accessions(fetch,wanted):
    """Intersect a taxon metadata selection with the exact local fetch snapshot."""
    wanted=set(wanted); available=set()
    with open(fetch,encoding='utf-8') as f:
        for line in f:
            parts=line.rstrip('\r\n').split('\t')
            if len(parts)<3: continue
            ids=[x for x in Path(parts[2]).parts if re.fullmatch(r'GC[AF]_\d+\.\d+',x)]
            if len(ids)==1 and ids[0] in wanted: available.add(ids[0])
    return sorted(available)
