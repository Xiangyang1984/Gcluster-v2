from gcluster.core.common import tsv, read_tsv, shutil, hashlib, defaultdict, dump
from collections import Counter
import re
from pathlib import Path

def cluster(db,out,runner,a,scope=None,tool=None,store=True,sequence_kind="protein"):
    scope=scope or a.cluster_scope; tool=tool or a.cluster_tool
    if sequence_kind not in ('protein','nucleotide') or (sequence_kind=='nucleotide' and tool!='orthofinder3'): raise ValueError('Nucleotide clustering supported only for OrthoFinder')
    field='nt' if sequence_kind=='nucleotide' else 'aa'
    out.mkdir(parents=True,exist_ok=True)
    local_by_genome=defaultdict(set) if scope=='local' else None
    if local_by_genome is not None:
        # A gene appearing in overlapping context windows is one input gene, but
        # distinct gene IDs with identical sequences remain distinct records.
        valid_genomes=set(db.valid_genomes())
        for feature in db.rows('feature'):
            gene=db.get('gene',feature['gene'])
            if gene and gene['genome'] in valid_genomes and gene['aa'] and gene[field]:
                local_by_genome[gene['genome']].add(gene['id'])
    genome_order=sorted(local_by_genome) if local_by_genome is not None else db.valid_genomes()
    def protein_rows():
        # Iterate one genome at a time so each proteome file is a true taxon unit.
        # No sequence-level dereplication is performed for any clustering engine.
        for genome in genome_order:
            selected=local_by_genome.get(genome,set()) if local_by_genome is not None else None
            fields='id genome aa' + (' nt' if field=='nt' else '')
            for row in db.select('gene',fields,genome=genome,order='id'):
                if selected is not None and row['id'] not in selected:
                    continue
                if row['aa'] and row[field]:
                    yield row['id'],row['genome'],row[field]
    identity=getattr(a,'family_identity',None); coverage=getattr(a,'family_coverage',None)
    def opt(flag,value,scale=1): return [flag,value if scale==1 else value/scale] if value is not None else []
    family_ev=getattr(a,'family_evalue',None)
    if tool=='diamond-mcl':
        identity=50 if identity is None else identity
        coverage=70 if coverage is None else coverage
        family_ev=1e-5 if family_ev is None else family_ev
    from gcluster.homology.shared_families import parameters
    proteomes=out/'proteomes'; proteomes.mkdir(exist_ok=True)
    # Remove stale per-genome FASTAs when a project is reclustered in a staging
    # directory or a previous interrupted attempt left extra taxon files.
    for stale in proteomes.glob('*.fasta'):
        stale.unlink()
    ids=set(); gene_genome={}; records_per_genome={}; allfa=out/'all.faa'
    with allfa.open('w',encoding='utf-8') as f:
        for genome in genome_order:
            genome_file=proteomes/(genome+'.fasta')
            count=0
            with genome_file.open('w',encoding='utf-8') as g:
                selected=local_by_genome.get(genome,set()) if local_by_genome is not None else None
                fields='id genome aa' + (' nt' if field=='nt' else '')
                for row in db.select('gene',fields,genome=genome,order='id'):
                    gene=row['id']; seq=row[field]
                    if selected is not None and gene not in selected:
                        continue
                    if not row['aa'] or not seq:
                        continue
                    if gene in ids:
                        raise ValueError('Duplicate gene ID in homology input: '+gene)
                    ids.add(gene); gene_genome[gene]=genome; count+=1
                    rec=f'>{gene}\n{seq}\n'; f.write(rec); g.write(rec)
            if count:
                records_per_genome[genome]=count
            else:
                genome_file.unlink(missing_ok=True)
    input_genomes=len(records_per_genome)
    requested_scope=getattr(a,'cluster_scope_requested',None) or getattr(a,'cluster_scope',scope)
    if scope is not None and getattr(a,'cluster_scope',scope)!=scope:
        requested_scope=scope  # e.g. pubAutoTree explicitly requires an independent global family pass
    from gcluster.homology.registry import ENGINES, scope_description, scope_input_label
    engine_label=ENGINES.get(tool).label if tool in ENGINES else tool
    print('[Gcluster] Homology analysis configuration:',flush=True)
    print(f'  Engine: {engine_label} ({tool})',flush=True)
    print(f'  Requested --cluster-scope: {requested_scope}',flush=True)
    print(f'  Resolved analysis scope: {scope}',flush=True)
    print(f'  Input proteins: {scope_input_label(scope)}',flush=True)
    print(f'  Input protein records: {len(ids)} across {input_genomes} genome/taxon proteomes',flush=True)
    print(f'  Scope details: {scope_description(tool,scope)}',flush=True)
    print('  Sequence-level deduplication: disabled; distinct gene IDs are retained even for identical sequences',flush=True)
    if tool=='orthomcl':
        print('  OrthoMCL taxon mapping: one FASTA proteome per input genome; genome-specific gene IDs retained',flush=True)
    print('  Flank-family display ranking: descending number of distinct genomes, then family ID',flush=True)
    scope_audit={
        'tool':tool,'engine_label':engine_label,'requested_scope':requested_scope,'resolved_scope':scope,
        'scope_description':scope_description(tool,scope),'input_label':scope_input_label(scope),
        'sequence_kind':sequence_kind,'input_protein_records':len(ids),'input_genomes':input_genomes,
        'proteome_files':len(records_per_genome),'records_per_genome':records_per_genome,
        'sequence_level_deduplication':False,
        'gene_id_policy':'one record per distinct gene ID; a gene repeated in overlapping context windows is included once',
        'identical_sequence_policy':'retain every distinct gene ID, including exact matches within or between genomes',
        'taxon_unit':'genome' if tool=='orthomcl' else None,
        'family_projection':'direct local clustering' if scope=='local' else 'global memberships projected onto extracted contexts',
        'flank_family_ranking':'descending distinct genome count; ties by family ID'
    }
    dump(out/'homology_analysis_summary.json',scope_audit)
    dump(out/'family_engine_parameters.json',{'tool':tool,'scope':scope,'requested_scope':requested_scope,'threads':a.threads,'input_protein_records':len(ids),'input_genomes':input_genomes,'sequence_level_deduplication':False,'identical_sequence_records_retained':True,'parameters':parameters(a,tool,sequence_kind),'policy':'native defaults when options omitted; DIAMOND+MCL is custom','custom_diamond_mcl':{'identity_percent':identity,'coverage_percent_both':coverage,'evalue':family_ev,'inflation':a.inflation} if tool=='diamond-mcl' else None,'workflow_exceptions':{'panaroo':'required clean-mode strict','panta':'genetic code from genome preparation','orthofinder3':'phylogenetic default; -og only if mcl requested','external':'administrator adapter controls defaults','panacota':'administrator adapter controls defaults'}.get(tool)})
    groups=defaultdict(list)
    if not ids: pass
    elif tool=='exact':
        for g,_,aa in protein_rows(): groups[hashlib.sha256(aa.encode()).hexdigest()].append(g)
    elif tool in ('mmseqs2','linclust'):
        runner.run([runner.exe('mmseqs'),'easy-linclust' if tool=='linclust' else 'easy-cluster',allfa,out/'cluster',out/'tmp',*opt('--min-seq-id',identity,100),*opt('-c',coverage,100),'--threads',a.threads], 'family_'+tool)
        with (out/'cluster_cluster.tsv').open() as f:
            for l in f:
                rep,g=l.strip().split('\t'); groups[rep].append(g)
    elif tool=='diamond-mcl':
        d=runner.exe('diamond'); runner.run([d,'makedb','--in',allfa,'--db',out/'protein','--threads',a.threads],'family_db')
        raw=out/'family_hits.tsv'; runner.run([d,'blastp','--query',allfa,'--db',out/'protein','--out',raw,'--outfmt','6','qseqid','sseqid','pident','qlen','slen','qstart','qend','sstart','send','bitscore','--max-target-seqs','0','--max-hsps','1','--threads',a.threads,'--evalue',family_ev],'family_search')
        abc=out/'edges.abc'
        with abc.open('w') as f:
            for g in sorted(ids): f.write(f'{g}\t{g}\t1\n')
            for l in raw.open():
                q,s,pi,ql,sl,qs,qe,ss,se,bits=l.split(); qc=100*(abs(int(qe)-int(qs))+1)/int(ql); sc=100*(abs(int(se)-int(ss))+1)/int(sl)
                if float(pi)>=identity and min(qc,sc)>=coverage: f.write(f'{q}\t{s}\t{max(1,float(bits))}\n')
        runner.run([runner.exe('mcl'),abc,'--abc','-I',a.inflation,'-te',a.threads,'-o',out/'mcl.txt'],'family_mcl')
        for i,l in enumerate((out/'mcl.txt').open()): groups[str(i)]=l.split()
    elif tool=='orthomcl':
        from gcluster.homology.orthomcl_engine import run_orthomcl
        run_orthomcl(out, proteomes, runner, a)
        with (out/'results'/'all_orthomcl.out').open(encoding='utf-8') as orthomcl_result:
            for i,l in enumerate(orthomcl_result):
                groups[str(i)]=re.findall(r'G\d+_P\d+',l.split(':',1)[-1])
    elif tool=='proteinortho':
        prefix=out/'proteinortho'
        runner.run([runner.exe('proteinortho'),'-project='+str(prefix),'-cpus='+str(a.threads),*(['-identity='+str(identity)] if identity is not None else []),*(['-cov='+str(coverage)] if coverage is not None else []),*sorted(proteomes.glob('*.fasta'))],'proteinortho',cwd=out)
        from gcluster.homology.adapters import proteinortho_groups
        groups.update(proteinortho_groups(Path(str(prefix)+'.proteinortho.tsv')))
    elif tool=='orthofinder3':
        if scope!='global': raise ValueError('OrthoFinder requires --cluster-scope global')
        mode=getattr(a,'orthofinder_mode','phylogenetic'); dest=out/'orthofinder'
        runner.run([runner.exe('orthofinder'),'-f',proteomes,*(['-d'] if sequence_kind=='nucleotide' else []),'-t',a.threads,'-a',a.threads,*(['-og'] if mode=='mcl' else []),'-o',dest],'orthofinder')
        from gcluster.homology.adapters import orthofinder_groups
        groups.update(orthofinder_groups(dest,mode))
    elif tool=='sonicparanoid':
        dest=out/'sonicparanoid'; runner.run([runner.exe('sonicparanoid'),'-i',proteomes,'-o',dest,'--threads',a.threads],'sonicparanoid')
        fs=list(dest.rglob('flat.ortholog_groups.tsv'))
        if len(fs)!=1: raise RuntimeError('Expected one flat.ortholog_groups.tsv; use version-specific import if needed')
        for i,l in enumerate(fs[0].open()):
            gs=re.findall(r'G\d+_P\d+',l)
            if gs: groups[str(i)]=gs
    elif tool in ('roary','panaroo','panta'):
        if scope!='global': raise ValueError(tool+' requires global scope')
        gffs=out/'gff'; gffs.mkdir()
        from itertools import groupby
        for gid,cs in groupby(db.select('contig','id genome seq'),key=lambda x:x[1]):
            with (gffs/(gid+'.gff')).open('w') as f:
                f.write('##gff-version 3\n'); contigs=list(cs)
                for c,_,seq in contigs:
                    for g,s,e,st in db.select('gene','id start end strand',contig=c,where=lambda r:bool(r['aa']) and not r['partial']):
                        f.write(f'{c}\tGcluster\tCDS\t{s+1}\t{e}\t.\t{"+" if st==1 else "-"}\t0\tID={g};locus_tag={g};gene={g};product=hypothetical_protein\n')
                f.write('##FASTA\n');
                for c,_,seq in contigs: f.write(f'>{c}\n{seq}\n')
        files=sorted(gffs.glob('*.gff')); dest=out/'pangenome'
        if tool=='roary': runner.run([runner.exe('roary'),'-p',a.threads,*opt('-i',identity),'-f',dest,*files],'roary',cwd=out)
        elif tool=='panta': runner.run([runner.exe('panta'),'main','-t',a.threads,*opt('-i',identity,100),*opt('--AL',coverage,100),*opt('--AS',coverage,100),'--table',a.genetic_code,'-o',dest,'-g',*files],'panta')
        else: runner.run([runner.exe('panaroo'),'-i',*files,'-o',dest,'--clean-mode','strict','-t',a.threads,*opt('--threshold',identity,100)],'panaroo')
        import csv
        fs=dest/'gene_presence_absence.csv'
        from gcluster.homology.adapters import pangenome_groups
        groups.update(pangenome_groups(fs,ids))
    elif tool=='fastoma':
        tree=runner.cfg.get('FASTOMA_SPECIES_TREE'); omamer=runner.cfg.get('FASTOMA_OMAMER_DB'); workflow=runner.cfg.get('FASTOMA_WORKFLOW')
        if not tree or not omamer or not workflow: raise ValueError('Configure FASTOMA_SPECIES_TREE, FASTOMA_OMAMER_DB, FASTOMA_WORKFLOW')
        inp=out/'fastoma_input'; (inp/'proteome').mkdir(parents=True);
        for p in proteomes.glob('*.fasta'): shutil.copyfile(p,inp/'proteome'/(p.stem+'.fa'))
        shutil.copyfile(tree,inp/'species_tree.nwk'); dest=out/'fastoma'
        runner.run([runner.exe('nextflow'),'run',workflow,'--input',inp,'--output_folder',dest,'--omamer_db',omamer], 'fastoma',cwd=out)
        fs=list(dest.rglob('RootHOGs.tsv'))
        if len(fs)!=1: raise RuntimeError('Expected one RootHOGs.tsv; use --family-file for version-specific output')
        # RootHOG TSV typically one membership row per gene; accumulate by root HOG ID.
        for i,l in enumerate(fs[0].open()):
            parts=l.rstrip('\n').split('\t'); gs=re.findall(r'G\d+_P\d+',l)
            if gs: groups[parts[0]].extend(gs)
    elif tool in ('panacota','external'):
        # External workflow wrapper must return explicit normalized membership TSV.
        dest=out/'external_families.tsv'; runner.run([runner.exe('panacota_adapter' if tool=='panacota' else 'family_adapter'),str(proteomes),str(allfa),str(dest),str(a.threads)],tool)
        for r in read_tsv(dest): groups[r['family']].append(r['gene'])
    elif tool=='import':
        if not a.family_file: raise ValueError('--family-file required')
        for r in read_tsv(a.family_file): groups[r['family']].append(r['gene'])
    else: raise ValueError(tool+' has no validated native adapter. Run externally and import gene/family TSV (--cluster-tool import).')
    if ids and tool not in ('exact','orthomcl','import') and not any(groups.values()): raise RuntimeError('Clustering returned no parseable families; inspect native output')
    assigned={}; clean=[]
    for key,gs in groups.items():
        gs=sorted(set(gs));
        if not gs: continue
        for g in gs:
            if g not in ids: raise ValueError('Unknown family member '+g)
            if g in assigned: raise ValueError('Gene in multiple families: '+g)
            assigned[g]=key
        clean.append(gs)
    clean.extend([g] for g in sorted(ids-set(assigned)))
    # Rank by unique genome occupancy, not paralog count; deterministic ties.
    ranked=sorted(((len({gene_genome[g] for g in gs}),gs) for gs in clean),key=lambda x:(-x[0],-len(x[1]),x[1][0]))
    mapping={g:f'HGF{i:07d}' for i,(_,gs) in enumerate(ranked,1) for g in gs}
    denominator=len(set(gene_genome.values()))
    tsv(out/'family_genome_prevalence.tsv',['rank','family','genome_count','protein_count','input_genomes','genome_percent','scope','first_gene'],((i,f'HGF{i:07d}',n,len(gs),denominator,round(100*n/denominator,6) if denominator else 0,scope,gs[0]) for i,(n,gs) in enumerate(ranked,1)))
    # Untranslated region features are individually tracked, not falsely grouped.
    if store:
        for g, in db.select('feature','gene',distinct=True):
            if g not in mapping: mapping[g]='UNASSIGNED_'+g
        db.extend('family',sorted(mapping.items(),key=lambda item:(item[1],item[0])));
        for row in db.select('feature','region gene'): db.update('feature',tuple(row),family=mapping[row['gene']])
        db.commit()
        tsv(out/'family_members.tsv',['gene','family'],sorted(mapping.items(),key=lambda item:(item[1],item[0])))
        tsv(out/'family_assignment_status.tsv',['gene','family','status'],((g,f,'native_group' if g in assigned else 'singleton_or_unreported' if g in ids else 'untranslated') for g,f in sorted(mapping.items(),key=lambda item:(item[1],item[0]))))
        if scope=='global': tsv(out/'global_gene_families.tsv',['gene','family'],sorted(mapping.items(),key=lambda item:(item[1],item[0])))
        from gcluster.homology.flank_rank import export_regional
        export_regional(db,out)
    else:
        tsv(out/'family_members.tsv',['gene','family'],sorted(mapping.items(),key=lambda item:(item[1],item[0])))
        tsv(out/'family_assignment_status.tsv',['gene','family','status'],((g,f,'native_group' if g in assigned else 'singleton_or_unreported') for g,f in sorted(mapping.items(),key=lambda item:(item[1],item[0]))))
    return mapping

def group_members(rows):
    from itertools import groupby
    for fam,grp in groupby(rows,key=lambda x:x[0]): yield fam,[r[1] for r in grp]
