"""Orchestrates the one-click workflow. Analysis implementations live in domain packages."""
import datetime
import shutil
import traceback
from pathlib import Path
from gcluster.core.common import Runner, config, dump, tsv, fa_write
from gcluster.core.store import Store
from gcluster.inputs.genomes import prepare, db_fetch
from gcluster.detection.search import search
from gcluster.context.regions import extract
from gcluster.homology.families import cluster
from gcluster.statistics.summary import type_and_stats
from gcluster.context.similarity import similarity_analysis
from gcluster.phylogeny.tree import phylogeny
from gcluster.visualization.render import render

from gcluster.cli.arguments import VERSION, validate
from gcluster.core.layout import stage_dirs, write_index
def serial(a): return {k:str(v) if isinstance(v,Path) else v for k,v in vars(a).items()}
def stage(out,name,**kw):
    print('[Gcluster] '+name,flush=True); dump(out/'00_Project'/'status.json',{'stage':name,**kw})
def convert_figures(out,a,runner):
    formats=set(getattr(a,'figure_formats','svg').split(','))
    if formats-{'svg','png','pdf'}: raise ValueError('Invalid --figure-formats')
    for fmt in sorted(formats-{'svg'}):
        for p in sorted(out.glob('*.svg')): runner.run([runner.exe('cairosvg'),p,'-f',fmt,'-o',p.with_suffix('.'+fmt)],'figure_'+fmt)

def manifest(db,out):
    tsv(out/'genome_manifest.tsv',['Genome_ID','Genome_Name','Source','SHA256','Status','Note'],db.rows('genome'))
    tsv(out/'contig_manifest.tsv',['Contig_ID','Genome_ID','Original_Contig','Length','Circular'],((r['id'],r['genome'],r['name'],len(r['seq']),r['circular']) for r in db.rows('contig')))
    tsv(out/'gene_manifest.tsv',['Gene_ID','Genome_ID','Contig_ID','Start_0based','End_exclusive','Strand','Original_LocusTag','Product','Partial','Feature_type','Gene_name'],db.select('gene','id genome contig start end strand locus product partial feature_type gene_name'))
    fa_write(out/'all_proteins.faa',db.select('gene','id aa',where=lambda r:bool(r['aa']))); fa_write(out/'all_CDS.fna',db.select('gene','id nt',where=lambda r:bool(r['nt']) and r['feature_type']!='RNA'))
def run(a):
    validate(a); cfg=config(a.config)
    from gcluster.homology.registry import check_engine
    import tempfile
    from gcluster.homology.shared_families import plan, write_cache
    tree_plan=plan(a,cfg)
    if tree_plan: print(f"[Gcluster] Tree family plan: {tree_plan.tool}; {'reuse global' if tree_plan.reuse else 'independent global'}; {tree_plan.reason}",flush=True)
    with tempfile.TemporaryDirectory() as tmp: check_engine(Runner(tmp,cfg),a.cluster_tool,a.orthomcl_search,probe=True)
    if a.tree in ('pubautotree','marker','ani'):
        from gcluster.phylogeny.pubautotree import check,tree_runs,is_core
        with tempfile.TemporaryDirectory() as tmp:
            for _,b in tree_runs(a): check(Runner(tmp,cfg),b,precomputed=is_core(b))
    if tree_plan:
        with tempfile.TemporaryDirectory() as tmp:
            r=Runner(tmp,cfg); check_engine(r,tree_plan.tool,a.orthomcl_search,probe=True)
            if a.tree=='core':
                from gcluster.phylogeny.native import check
                check(r,a)
    functional_mode = getattr(a, 'functional_annotation', 'none')
    arg_requested = functional_mode in ('arg', 'all')
    vf_requested = functional_mode in ('vf', 'all')
    if arg_requested and a.arg_tool == 'none':
        raise ValueError('ARG analysis was requested but --arg-tool none was selected')
    if vf_requested or (arg_requested and a.arg_tool == 'amrg'):
        from gcluster.annotation.amrg_tool import check as check_amrg_tool
        check_amrg_tool(Runner(tempfile.gettempdir(), cfg),
                        arg=(arg_requested and a.arg_tool == 'amrg'),
                        vf=vf_requested)
    if arg_requested and a.arg_tool == 'amrfinder':
        from gcluster.annotation.amrfinder import check as check_amrfinder
        check_amrfinder(Runner(tempfile.gettempdir(), cfg))
    if not (a.genomes or a.accessions or a.taxon): raise ValueError('Specify -d, --accessions or --taxon')
    if a.out is None: a.out=Path.cwd()/('Gcluster_result_'+datetime.datetime.now().strftime('%Y%m%d_%H%M%S_%f'))
    out=a.out; out.mkdir(parents=True,exist_ok=False); meta=out/'00_Project'; meta.mkdir(); dump(meta/'parameters.json',serial(a)); shutil.copyfile(a.config,meta/'program_paths.conf'); runner=Runner(meta/'logs',cfg)
    try:
        paths=[]
        if a.genomes:
            if not a.genomes.is_dir(): raise ValueError('-d must be a genome directory')
            for p in sorted(a.genomes.iterdir()):
                if p.is_file() and not p.name.startswith('.'):
                    # Invalid input is recorded as failed instead of silently skipped.
                    paths.append(p)
        if a.accessions or a.taxon:
            if not cfg.get('GENOMICDB_FETCH'): raise ValueError('Set GENOMICDB_FETCH in program_paths.conf')
            accessions=[]
            if a.accessions: accessions=[x.strip() for x in a.accessions.read_text().splitlines() if x.strip() and not x.startswith('#')]
            if a.taxon:
                from gcluster.inputs.genomes import taxon_accessions,available_accessions
                selected=taxon_accessions(cfg,a.taxon); local=available_accessions(cfg['GENOMICDB_FETCH'],selected); accessions+=local
                dump(meta/'taxon_selection.json',{'taxon':a.taxon,'metadata_matches':len(selected),'local_matches':len(local)})
                if not local: raise ValueError('Taxon has no version-matched entries in local GenomicDB fetch index')
            accessions=sorted(set(accessions));
            if not accessions or len(accessions)>a.max_db_genomes: raise ValueError('Empty or oversized GenomicDB selection; adjust --max-db-genomes')
            paths+=db_fetch(cfg['GENOMICDB_FETCH'],accessions,meta/'public_genomes',cfg.get('GENOMICDB_ROOT'))
        if not paths: raise ValueError('No input genomes')
        if len(set(map(str,paths)))!=len(paths): raise ValueError('Duplicate input paths')
        dirs=stage_dirs(out)
        for i in (1,2,3,4,7,8): dirs[i].mkdir(exist_ok=True)
        with Store(meta/'tables') as db:
            stage(out,'prepare_genomes');
            try: prepare(db,paths,dirs[1]/'prepared',runner,a)
            finally: manifest(db,dirs[1])
            stage(out,'identify_GOI'); targets,rescue,_=search(db,a.query,dirs[2],runner,a)
            stage(out,'extract_contexts'); extract(db,a,dirs[3]); stage(out,'infer_families'); cluster(db,dirs[4],runner,a)
            if tree_plan and tree_plan.reuse: write_cache(db,dirs[4],dirs[1],runner,a)
            stage(out,'statistics'); type_and_stats(db,dirs[8],targets,rescue,a)
            from gcluster.statistics.extended import extended_stats
            extended_stats(db,dirs[8],a)
            functional_mode = getattr(a, 'functional_annotation', 'none')
            arg_requested = functional_mode in ('arg', 'all')
            vf_requested = functional_mode in ('vf', 'all')
            if (arg_requested and a.arg_tool == 'amrg') or vf_requested:
                from gcluster.annotation.amrg_tool import run as run_amrg_tool
                stage(out, 'AMRG_TOOL_ARG_VF')
                run_amrg_tool(db, dirs[11]/'AMRG_TOOL', runner, a,
                              do_arg=(arg_requested and a.arg_tool == 'amrg'),
                              do_vf=vf_requested)
            if arg_requested and a.arg_tool == 'amrfinder':
                from gcluster.annotation.amrfinder import run as run_amrfinder
                stage(out, 'AMRFinderPlus_ARG')
                run_amrfinder(db, dirs[11]/'AMRFinderPlus', runner, a)
            stage(out,'similarity'); order=similarity_analysis(db,dirs[6],a)
            tree_order=[]
            if a.tree not in ('none','similarity') or a.tree_file:
                from gcluster.phylogeny.tree import TreeUnavailable
                from gcluster.phylogeny.pubautotree import tree_runs,is_core
                stage(out,'phylogeny'); status=[]
                for extra,b in tree_runs(a):
                    folder=dirs[5]/'additional'/extra if extra else dirs[5]
                    folder.mkdir(parents=True,exist_ok=True)
                    method=b.pubautotree_method if b.tree=='pubautotree' else ('import' if b.tree_file else 'iqtree2' if b.tree=='core' else b.tree)
                    try:
                        order_b=phylogeny(db,folder,runner,b,tree_plan if is_core(b) else None,dirs[4],dirs[1])
                        record={'status':'available','method':method,'display':getattr(b,'tree_display',None) or 'original'}
                        if not extra: tree_order=order_b
                    except TreeUnavailable as exc:
                        (folder/'genome_tree.nwk').unlink(missing_ok=True)
                        record={'status':'unavailable','method':method,'reason':str(exc),'requested_sort':a.sort}
                        print('[Gcluster] Tree unavailable: '+str(exc),flush=True)
                        if not extra and a.sort=='phylogeny': a.sort='genome'
                    dump(folder/'tree_status.json',record)
                    status.append({'role':'additional' if extra else 'primary','directory':str(folder.relative_to(out)),**record})
                dump(dirs[5]/'tree_runs.json',status)
                dump(meta/'parameters.json',serial(a))
            stage(out,'render'); render(db,dirs[9],a,order,tree_order); convert_figures(dirs[9],a,runner); db.commit()
        runner.versions(); write_index(out); stage(out,'completed',version=VERSION); print('Results:',out,flush=True)
    except BaseException as e:
        stage(out,'failed',error=str(e)); (meta/'error.log').write_text(traceback.format_exc()); raise

