"""Operations on a completed file-backed project, without rerunning detection or clustering."""
import argparse
import json
import shutil
import tempfile
from pathlib import Path
from gcluster.core.common import Runner, config, dump, read_tsv, fa_write
from gcluster.core.store import Store
from gcluster.context.similarity import similarity_analysis, SIM_FIELDS, SIM_DEFAULTS
from gcluster.visualization.render import render
from gcluster.core.layout import write_index
from gcluster.cli.arguments import RENDER_FIELDS, validate_similarity
from gcluster.core.pipeline import serial, convert_figures
def load_args(a):
    orig=json.loads((a.out/'00_Project'/'parameters.json').read_text()); sim=a.out/'00_Project'/'similarity_parameters.json'; orig.update({k:v for k,v in json.loads(sim.read_text()).items() if k in SIM_FIELDS} if sim.exists() else {}); plot_cfg=a.out/'00_Project'/'plot_parameters.json'; orig.update({k:v for k,v in json.loads(plot_cfg.read_text()).items() if k in RENDER_FIELDS} if plot_cfg.exists() else {}); orig.update({k:v for k,v in vars(a).items() if v is not None}); orig['out']=a.out; orig.setdefault('legend','all'); orig.setdefault('collapse_threshold',.95); orig.setdefault('reference_region',None); orig.setdefault('custom_order',None); 
    settings=a.out/'06_Similarity'/'similarity_settings.json'
    if settings.exists():
        orig.update({k:v for k,v in json.loads(settings.read_text()).items() if k in SIM_FIELDS})
        orig.update({k:v for k,v in vars(a).items() if k in SIM_FIELDS and v is not None})
    if not settings.exists(): orig.setdefault("similarity_statistics","selected")
    for k,v in SIM_DEFAULTS.items(): orig.setdefault(k,v)
    orig.setdefault('display_mode','auto'); orig.setdefault('display_top',20); orig.setdefault('gct_limit',50)
    orig.setdefault('similarity_tree_display','representatives'); orig.setdefault('color_singletons',False)
    result=argparse.Namespace(**orig)
    validate_similarity(result)
    # plotting/similarity do not need original input files or rerun validation of search settings
    if not 0<result.collapse_threshold<=1: raise ValueError('Invalid collapse threshold')
    if result.page_size<1 or result.max_similarity_types<1 or result.max_matrix_regions<1 or result.similarity_samples<1: raise ValueError('Invalid plotting/similarity limits')
    if result.display_top<1 or result.gct_limit<0: raise ValueError('Invalid display limits')
    if result.display_mode in ('representatives','top') and result.sort=='phylogeny': raise ValueError('Representative display cannot be combined with host-phylogeny ordering')
    if getattr(result,'tree',None)=='similarity' and result.sort=='phylogeny': raise ValueError('Context similarity tree is not host phylogeny; use --sort similarity')
    if result.sort=='auto': result.sort='similarity' if getattr(result,'tree',None)=='similarity' else 'phylogeny' if (a.out/'05_Phylogeny'/'genome_tree.nwk').is_file() else 'genome'
    return result

def reopen(a):
    path=a.out/'00_Project'/'tables'
    if not path.is_dir(): raise ValueError('Missing plain-file project tables')
    return Store(path)

def plot(a):
    x=load_args(a); out=a.out
    # Compare against the settings that actually generated the current order, not new CLI values.
    settings=out/'06_Similarity'/'similarity_settings.json'
    if settings.exists(): stored=json.loads(settings.read_text())
    else:
        stored=json.loads((out/'00_Project'/'parameters.json').read_text())
        old=out/'00_Project'/'similarity_parameters.json'
        if old.exists(): stored.update(json.loads(old.read_text()))
        stored.setdefault("similarity_statistics","selected")
        stored.update({k:v for k,v in SIM_DEFAULTS.items() if k not in stored})
    changed=[k for k in SIM_FIELDS if getattr(a,k,None) is not None and getattr(x,k)!=stored.get(k)]
    if changed: raise ValueError('Plot-only cannot change similarity settings ('+', '.join(changed)+'); use Gcluster.pl similarity to recompute')
    with reopen(a) as db:
        order=[r['region'] for r in read_tsv(out/'06_Similarity'/'region_similarity_order.tsv')]; treepath=out/'05_Phylogeny'/'tree_mapping.tsv'; tree_order=[r['genome'] for r in read_tsv(treepath)] if treepath.exists() else []
        # render into new directories, replace only after success
        import tempfile
        with tempfile.TemporaryDirectory(prefix='gcluster_plot_',dir=out) as tmp:
            tmp=Path(tmp)
            render(db,tmp/'09_Figures',x,order,tree_order,data_root=out)
            convert_figures(tmp/'09_Figures',x,Runner(out/'00_Project'/'logs',config(a.config or out/'00_Project'/'program_paths.conf')))
            for name in ('09_Figures','10_Report'):
                if (out/name).exists(): shutil.rmtree(out/name)
                shutil.move(str(tmp/name),str(out/name))
        dump(out/'00_Project'/'plot_parameters.json',serial(x))
        write_index(out)

def resim(a):
    x=load_args(a); out=a.out
    if getattr(a,'similarity_method',None) in ('nucleotide','protein','hybrid') and getattr(a,'collapse',None) is None: x.collapse='none'
    # Compute and render into staging directories first. Invalid render options must not
    # overwrite the existing similarity files or figures.
    with reopen(a) as db, tempfile.TemporaryDirectory(prefix='gcluster_sim_',dir=out) as tmp:
        tmp=Path(tmp); dest=tmp/'06_Similarity'; order=similarity_analysis(db,dest,x)
        treepath=out/'05_Phylogeny'/'tree_mapping.tsv'
        tree_order=[r['genome'] for r in read_tsv(treepath)] if treepath.exists() else []
        render(db,tmp/'09_Figures',x,order,tree_order,data_root=out,similarity_root=dest)
        convert_figures(tmp/'09_Figures',x,Runner(out/'00_Project'/'logs',config(a.config or out/'00_Project'/'program_paths.conf')))
        for name in ('06_Similarity','09_Figures','10_Report'):
            if (out/name).exists(): shutil.rmtree(out/name)
            shutil.move(str(tmp/name),str(out/name))
    dump(out/'00_Project'/'similarity_parameters.json',serial(x))
    dump(out/'00_Project'/'plot_parameters.json',serial(x))
    write_index(out)


def recluster(a):
    """Reinfer HGF assignments from saved CDS/context tables, then rebuild all family-dependent outputs."""
    import csv, datetime, os
    from gcluster.homology.families import cluster
    from gcluster.homology.registry import check_engine, resolve_scope
    from gcluster.statistics.summary import type_and_stats
    from gcluster.statistics.extended import extended_stats
    from gcluster.context.similarity import similarity_analysis
    from gcluster.visualization.render import render
    from gcluster.core.layout import write_index
    from gcluster.core.store import Store
    from gcluster.core.common import tsv, read_tsv, dump
    from gcluster.visualization.colors import resolve_style

    x=load_args(a); out=a.out
    meta=out/'00_Project'; tables=meta/'tables'
    if not (meta/'parameters.json').is_file() or not tables.is_dir():
        raise ValueError('Recluster requires a complete project with 00_Project/parameters.json and 00_Project/tables; a report-only archive is insufficient')
    old=json.loads((meta/'parameters.json').read_text())
    if getattr(a,'family_native_defaults',False) or (a.cluster_tool is not None and a.cluster_tool!=old.get('cluster_tool')):
        for k,v in {'family_identity':None,'family_coverage':None,'family_evalue':None,'inflation':1.5,'orthomcl_search':'diamond','orthomcl_cutoff':'1e-5,0,50,0','orthofinder_mode':'phylogenetic'}.items():
            setattr(x,k,getattr(a,k,None) if getattr(a,k,None) is not None else v)
        if a.cluster_scope is None: x.cluster_scope='auto'
    if x.cluster_scope not in ('auto','local','global'): raise ValueError('Invalid --cluster-scope')
    x.cluster_scope_requested = (a.cluster_scope if a.cluster_scope is not None else getattr(x, 'cluster_scope_requested', x.cluster_scope))
    x.cluster_scope=resolve_scope(x.cluster_tool,x.cluster_scope)
    if x.cluster_tool == 'orthomcl' or getattr(x, 'tree_cluster_tool', 'auto') == 'orthomcl':
        from gcluster.homology.orthomcl_engine import normalize_orthomcl_cutoff
        x.orthomcl_cutoff = normalize_orthomcl_cutoff(getattr(x, 'orthomcl_cutoff', None))
    if any(v is not None and not 0<v<=100 for v in (x.family_identity,x.family_coverage)) or x.inflation<=1 or (getattr(x,'family_evalue',None) is not None and not 0<x.family_evalue<float('inf')):
        raise ValueError('Invalid family identity/coverage/inflation')
    if x.cluster_tool=='import' and not x.family_file:
        raise ValueError('--cluster-tool import requires --family-file')
    if x.family_file and not Path(x.family_file).is_file():
        raise ValueError('Family membership file does not exist: '+str(x.family_file))
    resolve_style(x)
    if getattr(x,'metadata',None) and not Path(x.metadata).is_file():
        x.metadata=None
    cfg=config(a.config or (meta/'program_paths.conf'))
    runner=Runner(meta/'logs',cfg)
    with tempfile.TemporaryDirectory(prefix='gcluster_recluster_check_') as check_tmp:
        check_engine(Runner(check_tmp,cfg),x.cluster_tool,x.orthomcl_search,probe=True)

    table_names=('family','feature','region')
    timestamp=datetime.datetime.now().strftime('%Y%m%d_%H%M%S')
    with tempfile.TemporaryDirectory(prefix='gcluster_recluster_',dir=out) as work:
        work=Path(work); stage_root=work/'stage'; backup_tables=work/'table_backup'; backup_tables.mkdir()
        for name in table_names:
            source=tables/(name+'.jsonl')
            if source.exists(): shutil.copy2(source,backup_tables/source.name)
        # Copy unchanged project artifacts needed by the rebuilt statistics/report.
        for name in ('01_Genomes','02_Interested_Gene','03_Genomic_Context','11_Functional_Annotation'):
            source=out/name
            if source.is_dir(): shutil.copytree(source,stage_root/name)
        for name in ('04_Gene_Families','06_Similarity','07_Context_Types','08_Statistics','09_Figures','10_Report'):
            (stage_root/name).mkdir(parents=True,exist_ok=True)

        db=None; db_updated=False
        try:
            db=Store(tables)
            print('[Gcluster] recluster: infer new homologous protein families from saved CDS',flush=True)
            mapping=cluster(db,stage_root/'04_Gene_Families',runner,x,scope=x.cluster_scope,tool=x.cluster_tool,store=False)
            if not mapping:
                raise RuntimeError('Selected homology engine returned no family assignments')
            # Update append-only family/feature tables only after the external engine succeeds.
            for gene,family in sorted(mapping.items()):
                db.add('family',(gene,family))
            for row in db.select('feature','region gene'):
                family=mapping.get(row['gene'])
                if family is None:
                    gene=db.get('gene',row['gene'])
                    if gene and gene['aa']:
                        raise RuntimeError('New family map omitted a displayed flank protein: '+row['gene'])
                    family='UNASSIGNED_'+row['gene']
                    mapping[row['gene']]=family
                    db.add('family',(row['gene'],family))
                db.update('feature',(row['region'],row['gene']),family=family)
            db.commit(); db_updated=True
            from gcluster.homology.flank_rank import export_regional
            family_dir=stage_root/'04_Gene_Families'
            export_regional(db,family_dir)
            if x.cluster_scope=='global':
                tsv(family_dir/'global_gene_families.tsv',['gene','family'],sorted(mapping.items(),key=lambda item:(item[1],item[0])))
            tsv(family_dir/'family_members.tsv',['gene','family'],sorted(mapping.items(),key=lambda item:(item[1],item[0])))
            status_file=family_dir/'family_assignment_status.tsv'
            statuses={r['gene']:r['status'] for r in read_tsv(status_file)}
            tsv(status_file,['gene','family','status'],((g,f,statuses.get(g,'untranslated')) for g,f in sorted(mapping.items(),key=lambda item:(item[1],item[0]))))

            distribution=stage_root/'02_Interested_Gene'/'GOI_distribution.tsv'
            summary=stage_root/'02_Interested_Gene'/'GOI_distribution_summary.tsv'
            if not summary.is_file():
                raise ValueError('Missing saved GOI distribution summary; cannot reconstruct target set')
            targets=sorted({r['target'] for r in read_tsv(summary)})
            rescue=[]
            if distribution.is_file():
                rescue=[(r['genome'],r['target']) for r in read_tsv(distribution) if r.get('rescue_candidate')=='1']
            print('[Gcluster] recluster: recalculate GCT and family statistics',flush=True)
            type_and_stats(db,stage_root/'08_Statistics',targets,rescue,x)
            extended_stats(db,stage_root/'08_Statistics',x)
            print('[Gcluster] recluster: recompute GCT representative similarity',flush=True)
            order=similarity_analysis(db,stage_root/'06_Similarity',x)

            # A global family change invalidates a host core tree only when its recorded
            # provenance says that it reused the previous Gcluster global family map.
            # Marker/tANI trees and independently inferred core trees are not affected.
            tree_stale=False
            provenance=out/'05_Phylogeny'/'tree_family_provenance.json'
            if x.cluster_scope=='global' and provenance.is_file():
                provenance_data=json.loads(provenance.read_text())
                if provenance_data.get('source')=='shared_global':
                    old_map_file=out/'04_Gene_Families'/'global_gene_families.tsv'
                    old_map={r['gene']:r['family'] for r in read_tsv(old_map_file)} if old_map_file.is_file() else {}
                    tree_stale=(not old_map or old_map!=mapping)
            elif x.cluster_scope=='global' and getattr(x,'tree_family_source','auto')=='shared':
                # Older project without provenance: conservative fallback for an
                # explicitly requested shared core-tree configuration.
                tree_stale=getattr(x,'tree','none') in ('core','pubautotree','iqtree2')
            tree_order=[]
            if not tree_stale and (out/'05_Phylogeny').is_dir():
                shutil.copytree(out/'05_Phylogeny',stage_root/'05_Phylogeny',dirs_exist_ok=True)
                tree_mapping=stage_root/'05_Phylogeny'/'tree_mapping.tsv'
                if tree_mapping.is_file(): tree_order=[r['genome'] for r in read_tsv(tree_mapping)]
            elif tree_stale:
                dump(meta/'recluster_tree_status.json',{'status':'stale_after_global_recluster',
                     'reason':'Global homologous-family assignments changed; the previous host core tree may have reused those families. Rerun the full analysis to rebuild the host tree.'})

            print('[Gcluster] recluster: render figures and offline report',flush=True)
            render(db,stage_root/'09_Figures',x,order,tree_order,data_root=stage_root,similarity_root=stage_root/'06_Similarity')
            convert_figures(stage_root/'09_Figures',x,runner)
            write_index(stage_root)
            db.commit()
        except BaseException:
            if db is not None:
                try: db.close()
                except Exception: pass
                db=None
            # Roll back the append-only internal tables if a downstream stage failed.
            for name in table_names:
                source=backup_tables/(name+'.jsonl')
                target=tables/(name+'.jsonl')
                if source.exists(): shutil.copy2(source,target)
            raise
        finally:
            if db is not None:
                db.close()

        # Replace dependent result directories only after all analysis/rendering succeeds.
        replace_names=('02_Interested_Gene','03_Genomic_Context','04_Gene_Families','06_Similarity',
                       '07_Context_Types','08_Statistics','09_Figures','10_Report')
        old_root=work/'old'; old_root.mkdir()
        moved_old=[]; moved_new=[]
        try:
            for name in replace_names:
                target=out/name
                if target.exists():
                    shutil.move(str(target),str(old_root/name)); moved_old.append(name)
                source=stage_root/name
                if source.exists():
                    shutil.move(str(source),str(target)); moved_new.append(name)
            if tree_stale:
                dump(meta/'recluster_tree_status.json',{'status':'stale_after_global_recluster',
                     'reason':'Global homologous-family assignments changed; the previous host core tree may have reused those families. Rerun the full analysis to rebuild the host tree.'})
            # Keep the original run parameters, but update the settings that now define current family assignments.
            dump(meta/'parameters.json',serial(x))
            dump(meta/'similarity_parameters.json',{k:getattr(x,k,SIM_DEFAULTS.get(k)) for k in SIM_FIELDS})
            dump(meta/'plot_parameters.json',{k:(str(getattr(x,k)) if isinstance(getattr(x,k,None),Path) else getattr(x,k,None)) for k in RENDER_FIELDS})
            hist=meta/'recluster_history.tsv'
            fields=['timestamp','cluster_tool','cluster_scope','family_identity','family_coverage','orthomcl_search','orthomcl_cutoff','inflation','threads','similarity_scope','similarity_method','similarity_order']
            record=[timestamp,x.cluster_tool,x.cluster_scope,x.family_identity,x.family_coverage,
                    getattr(x,'orthomcl_search','diamond') if x.cluster_tool=='orthomcl' else '',
                    getattr(x,'orthomcl_cutoff','1e-5,0,50,0') if x.cluster_tool=='orthomcl' else '',
                    x.inflation,x.threads,x.similarity_scope,x.similarity_method,x.similarity_order]
            if hist.exists():
                with hist.open('a',encoding='utf-8') as f: f.write('\t'.join(map(str,record))+'\n')
            else: tsv(hist,fields,[record])
            write_index(out)
        except BaseException:
            # Restore prior result directories and table state if the final swap fails.
            for name in moved_new:
                target=out/name
                if target.exists(): shutil.rmtree(target)
            for name in moved_old:
                source=old_root/name
                if source.exists(): shutil.move(str(source),str(out/name))
            for name in table_names:
                source=backup_tables/(name+'.jsonl')
                if source.exists(): shutil.copy2(source,tables/(name+'.jsonl'))
            raise
    print('[Gcluster] Recluster completed. Genome annotation and GOI detection were not rerun.',flush=True)
    print('Results:',out,flush=True)


def export(a):
    with reopen(a) as db:
        def region_ids():
            if a.region:
                r=db.get('region',a.region)
                if not r: raise ValueError('Unknown region')
                return [a.region]
            if a.gct:return [r['id'] for r in db.rows('region') if r['gct']==a.gct]
            if a.genome:return [r['id'] for r in db.rows('region',genome=a.genome)]
            if a.gene:return sorted({r['region'] for r in db.rows('feature',gene=a.gene)})
            return sorted({f['region'] for r in db.rows('family',family=a.family) for f in db.rows('feature',gene=r['gene'])})
        if a.type=='region': records=((r,db.get('region',r)['seq']) for r in region_ids())
        elif a.type=='genome':
            if not a.genome: raise ValueError('--type genome requires --genome')
            records=iter(db.select('contig','id seq',genome=a.genome))
        else:
            if a.gene: ids=[a.gene]
            elif a.family: ids=[r['gene'] for r in db.rows('family',family=a.family)]
            elif a.genome: ids=[r['id'] for r in db.rows('gene',genome=a.genome)]
            else: ids=sorted({f['gene'] for r in region_ids() for f in db.region_features(r)})
            field='aa' if a.type=='faa' else 'nt'; records=((g,db.get('gene',g)[field]) for g in ids if db.get('gene',g) and db.get('gene',g)[field])
        a.output.parent.mkdir(parents=True,exist_ok=True)
        import itertools
        first=next(records,None)
        if first is None: raise ValueError('No matching sequence')
        fa_write(a.output,itertools.chain([first],records)); print('Export:',a.output)

