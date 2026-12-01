"""Bridge to the bundled pubAutoTree workflow; no separate installation or SQL."""
import os
import re
import shutil
import subprocess
from pathlib import Path
from gcluster.core.common import ROOT, dump, fa_write

MODES = ('pubautotree', 'marker', 'ani')
BUNDLED = {'TRIMAL', 'CLONALFRAMEML', 'MODELTEST_NG'}


# User-facing method selection is independent of the historical profile token.
METHOD_KEYS = {'core':'pubautotree','marker':'marker','tani':'ani'}
OPTION_CHOICES = {
    'pubautotree_method': ('core','marker','tani'),
    'tree_sequence': ('protein','nucleotide'),
    'tree_sites': ('all','snp'),
    'tree_recombination': ('none','clonalframeml'),
    'tree_model_selection': ('custom','modelfinder','modeltest-ng','jmodeltest','prottest','jmodeltest-prottest'),
    'tree_alignment': ('muscle','mafft','codon'),
    'tree_display': ('original','filtered'),
    'tree_taxonomy': ('yes','no'),
    'tree_marker_infer': ('yes','no'),
}
CORE_ONLY = ('tree_sites','tree_recombination','tree_alignment','tree_display')

def normalize_tree(a):
    tree=getattr(a,'tree',None)
    if tree is None: return
    tree=tree.lower(); tree='core' if tree=='iqtree2' else tree; method=getattr(a,'pubautotree_method',None)
    raw=getattr(a,'pubautotree_profile',None)
    if tree=='pubautotree' and raw and method is None:
        method={'SNP':'core','GENE':'marker','ANI':'tani'}.get(raw.split('#')[0])
    extra=getattr(a,'pubautotree_additional_methods',None) or []
    if isinstance(extra,str): extra=[x.strip().lower() for x in extra.split(',')]
    if any(x not in METHOD_KEYS for x in extra) or len(set(extra))!=len(extra):
        raise ValueError('Additional methods must be distinct comma-separated core,marker,tani')
    if tree in ('marker','ani'):
        alias={'marker':'marker','ani':'tani'}[tree]
        if method and method!=alias: raise ValueError('Conflicting tree method and legacy tree alias')
        tree='pubautotree'; method=alias
    if tree=='pubautotree': method=method or 'core'
    elif method or extra or any(getattr(a,k,None) is not None for k in (*OPTION_CHOICES,'tree_model','pubautotree_profile')):
        raise ValueError('pubAutoTree options require --tree pubAutoTree')
    if method in extra: raise ValueError('Additional methods must not repeat primary method')
    a.tree=tree; a.pubautotree_method=method; a.pubautotree_additional_methods=extra
    if tree=='pubautotree':
        if method!='core' and any(getattr(a,k,None) is not None for k in CORE_ONLY):
            raise ValueError('Core sequence/site/alignment/recombination display options require --pubautotree-method core')
        if method=='tani' and any(getattr(a,k,None) is not None for k in ('tree_sequence','tree_model','tree_model_selection','tree_marker_infer')):
            raise ValueError('tANI does not use alignment sequence or substitution model options')
        if method=='marker' and getattr(a,'tree_sequence',None) not in (None,'protein'):
            raise ValueError('Marker genes use protein sequences')
        if method!='marker' and getattr(a,'tree_marker_infer',None) is not None:
            raise ValueError('--tree-marker-infer applies only to marker method')

def mode_for(a):
    # Also accepts older programmatic clients that have not normalized arguments.
    return METHOD_KEYS[getattr(a,'pubautotree_method',None) or 'core'] if a.tree.lower()=='pubautotree' else a.tree.lower()

def is_core(a):
    return a.tree=='core' or (a.tree.lower()=='pubautotree' and mode_for(a)=='pubautotree')

def tree_runs(a):
    """Primary method receives explicit profile overrides; additional methods use their own configured profiles."""
    from copy import copy
    yield None,a
    if a.tree=='pubautotree':
        for method in getattr(a,'pubautotree_additional_methods',[]) or []:
            b=copy(a)
            for key in (*OPTION_CHOICES,'tree_model','pubautotree_profile'): setattr(b,key,None)
            b.pubautotree_method=method; b.pubautotree_additional_methods=[]; b.tree_run_label=method
            yield method,b

def has_core(a):
    return any(is_core(b) for _,b in tree_runs(a))

def effective_settings(cfg,a):
    mode=mode_for(a)
    cfg=dict(cfg)
    raw=getattr(a,'pubautotree_profile',None)
    if raw is not None:
        cfg['PUBAUTOTREE_'+mode.upper()+'_PROFILE']=raw
    # Apply typed overrides before validating the effective legacy profile.
    key='PUBAUTOTREE_'+mode.upper()+'_PROFILE'
    p=cfg.get(key,'').split('#')
    if len(p)!=16: raise ValueError(key+' requires 16 fields')
    # GTDB infer needs a marker-union MSA, not available for core/tANI taxonomy-only calls.
    if mode!='marker': p[4]='F'
    seq=getattr(a,'tree_sequence',None); sites=getattr(a,'tree_sites',None)
    if seq or sites:
        seq=seq or ('nucleotide' if p[15].startswith('nucleotide') else 'protein')
        sites=sites or ('snp' if p[15].endswith('_SNP') else 'all')
        p[15]=('nucleotide' if seq=='nucleotide' else 'aminoacid')+('_SNP' if sites=='snp' else '')
    if getattr(a,'tree_recombination',None): p[9]='T' if a.tree_recombination=='clonalframeml' else 'F'
    if getattr(a,'tree_taxonomy',None): p[5]='T' if a.tree_taxonomy=='yes' else 'F'
    if getattr(a,'tree_marker_infer',None): p[4]='T' if a.tree_marker_infer=='yes' else 'F'
    selection=getattr(a,'tree_model_selection',None); model=getattr(a,'tree_model',None)
    if selection: p[3]='customedModel' if selection=='custom' else selection
    if model is not None:
        if selection not in (None,'custom'): raise ValueError('--tree-model requires custom model selection')
        p[3]='customedModel'
    idx=1 if mode=='pubautotree' else 2
    nucleotide=p[15].startswith('nucleotide')
    if model=='auto' or (model is None and (seq is not None or sites is not None)):
        p[idx]='GTR+G' if nucleotide else 'LG+G'
    elif model is not None: p[idx]=model
    if mode!='ani':
        if p[3]=='customedModel':
            base=p[idx].split('+')[0].upper()
            dna={'JC','JC69','K80','K2P','K81','F81','HKY','HKY85','TN93','TRN','TPM1','TPM2','TPM3','TIM','TIM1','TIM2','TIM3','TVM','SYM','GTR','UNREST'}
            aa={'LG','LG4M','LG4X','WAG','JTT','JTTDCMUT','DAYHOFF','DCMUT','MTREV','MTMAM','MTART','MTZOA','VT','BLOSUM62','RTREV','CPREV','HIVB','HIVW','FLU','STMTREV','DEN','Q.PFAM','Q.BIRD','Q.INSECT','Q.MAMMAL','Q.PLANT','Q.YEAST','Q.LG','PROTGTR','GTR20'}
            if not re.fullmatch(r'[A-Za-z0-9_.+{}\-,]+',p[idx]) or base not in (dna if nucleotide else aa):
                raise ValueError('Custom model is incompatible with alignment alphabet or unsupported: '+p[idx])
            if 'ASC' in p[idx].upper() and not p[15].endswith('_SNP'): raise ValueError('ASC correction is only for SNP-only alignment')
        if (p[3]=='jmodeltest' and not nucleotide) or (p[3]=='prottest' and nucleotide): raise ValueError('Model selector incompatible with alignment alphabet')
    if getattr(a,'tree_alignment',None)=='codon' and not nucleotide: raise ValueError('Codon alignment requires nucleotide sequences')
    if getattr(a,'tree_display',None)=='filtered' and p[9]!='T': raise ValueError('Filtered tree display requires ClonalFrameML')
    cfg[key]='#'.join(p)
    return settings(cfg,mode,getattr(a,'core_percent',95))

def settings(cfg, mode, occupancy=95):
    home = Path(cfg.get('PUBAUTOTREE_HOME') or ROOT/'third_party/pubAutoTree').resolve()
    prefix = 'PUBAUTOTREE_'+mode.upper()
    profile = cfg.get(prefix+'_PROFILE','').split('#')
    expected = {'pubautotree':'SNP','marker':'GENE','ani':'ANI'}[mode]
    if len(profile) != 16 or profile[0] != expected:
        raise ValueError(f'{prefix}_PROFILE must have 16 fields and start with {expected}')
    if not 0<float(occupancy)<=100: raise ValueError('Core occupancy must be in (0,100]')
    profile[7] = str(float(occupancy)).rstrip('0').rstrip('.') if float(occupancy)%1 else str(int(occupancy))
    if any(profile[i] not in ('T','F') for i in (4,5,9,10)):
        raise ValueError('Invalid pubAutoTree boolean profile setting')
    if expected == 'SNP' and profile[6] not in ('orthofinder_protein','orthofinder_gene','orthofinder','roary'):
        raise ValueError('Unsupported pubAutoTree core-gene inference method')
    if expected == 'SNP' and profile[15] not in ('aminoacid','nucleotide','aminoacid_SNP','nucleotide_SNP'):
        raise ValueError('pubAutoTree alignment must be aminoacid, nucleotide, aminoacid_SNP or nucleotide_SNP')
    if profile[9]=='T' and (expected!='SNP' or not profile[15].startswith('nucleotide')):
        raise ValueError('ClonalFrameML requires nucleotide core-gene alignment')
    if expected=='SNP' and profile[15]=='aminoacid_SNP':
        raise ValueError('snp-sites accepts nucleotide alignments only; use aminoacid or nucleotide_SNP')
    if expected in ('GENE','ANI') and profile[15]!='aminoacid':
        raise ValueError('Marker and tANI profiles must keep aminoacid compatibility field')
    if profile[10]=='T':
        raise ValueError('Gcluster does not run pubAutoTree external genome quality filtering; use prefiltered genomes')
    result=Path(cfg.get(prefix+'_TREE','raxml_workplace/maintree.raxml.support'))
    if result.is_absolute() or '..' in result.parts: raise ValueError('Invalid pubAutoTree result path')
    return home, profile, result


def needed(profile,precomputed=False):
    kind=profile[0]; keys={'PERL','BASH'}
    if kind in ('SNP','GENE'):
        keys.update(('RAXML_NG','TRIMAL'))
        if kind=='GENE': keys.update(('GTDBTK','MUSCLE'))
        elif profile[5]=='T': keys.add('GTDBTK')
        if kind=='SNP':
            if precomputed: keys.add('MUSCLE')
            elif profile[6]=='roary': keys.update(('PROKKA','ROARY','QUERY_PAN_GENOME','PAN_GENOME_CORE_ALIGNMENT','MUSCLE'))
            else: keys.update(('PRODIGAL','ORTHOFINDER','MUSCLE'))
            if profile[15].endswith('SNP') or profile[9]=='T': keys.add('SNP_SITES')
            if profile[9]=='T': keys.add('CLONALFRAMEML')
        model=profile[3]
        if model=='modeltest-ng': keys.add('MODELTEST_NG')
        elif model=='modelfinder': keys.add('IQTREE2')
        elif model in ('jmodeltest','prottest','jmodeltest-prottest'): keys.add('JAVA')
        elif model!='customedModel': raise ValueError('Invalid pubAutoTree model selection option: '+model)
    else:
        keys.update(('SKANI','BLASTN','MAKEBLASTDB','RSCRIPT','PYTHON'))
        if profile[5]=='T': keys.add('GTDBTK')
    return sorted(keys)


def effective_needed(profile,precomputed,args=None):
    keys=needed(profile,precomputed)
    if precomputed and getattr(args,'tree_alignment',None) in ('mafft','codon'):
        keys=sorted((set(keys)-{'MUSCLE'})|{'MAFFT'})
    return keys

def check(runner,mode,occupancy=95,precomputed=False):
    args=mode if not isinstance(mode,str) else None
    if args is not None:
        home,profile,result=effective_settings(runner.cfg,args); mode=mode_for(args)
    else: home,profile,result=settings(runner.cfg,mode,occupancy)
    if not (home/'Tree_Pipeline.pl').is_file() or not (home/'lib/ProgramConfig.pm').is_file():
        raise RuntimeError('Incomplete bundled pubAutoTree at '+str(home))
    keys=effective_needed(profile,precomputed,args)
    errors=[]
    for key in keys:
        try: runner.probe(key)
        except Exception as exc: errors.append(f'{key}: {exc}')
    if 'GTDBTK' in keys:
        data=runner.cfg.get('GTDBTK_DATA_PATH','')
        if not data or not Path(data).is_dir(): errors.append('GTDBTK_DATA_PATH: configure the installed GTDB-Tk reference data directory')
    if 'JAVA' in keys:
        model=profile[3]
        jars=['JMODELTEST_JAR' if model=='jmodeltest' or (model=='jmodeltest-prottest' and profile[15].startswith('nucleotide') and profile[0]=='SNP') else 'PROTTEST_JAR']
        for key in jars:
            if not Path(runner.cfg.get(key,'')).is_file(): errors.append(key+': missing bundled JAR')
    if mode=='ani' and not errors:
        checks=[('PYTHON',['-c','import numpy, scipy, pandas, matplotlib']),
                ('RSCRIPT',['--vanilla','-e','p <- c("ape","phangorn","MASS","Matrix","reshape2","OpenMx","stringr"); m <- p[!vapply(p,requireNamespace,logical(1),quietly=TRUE)]; if(length(m)){cat(paste(m,collapse=" ")); quit(status=1)}'])]
        for key,args in checks:
            try:
                result=subprocess.run(runner.argv(key)+args,capture_output=True,text=True,timeout=120)
                if result.returncode: errors.append(key+' packages: '+(result.stdout+result.stderr)[-1500:])
            except Exception as exc: errors.append(key+' packages: '+str(exc))
    if errors: raise RuntimeError('pubAutoTree prerequisites missing:\n'+'\n'.join(errors))
    return keys


def infer(db,out,runner,a,gids,dest,precomputed=None):
    home,profile,result=effective_settings(runner.cfg,a)
    # Several upstream Perl helpers build shell commands from paths. Do not pass
    # paths containing whitespace/metacharacters to those unquoted legacy helpers.
    for path in (home,out.resolve()):
        if not re.fullmatch(r'[A-Za-z0-9_./-]+',str(path)):
            raise ValueError('pubAutoTree requires ASCII paths without spaces/shell metacharacters: '+str(path))
    inputs=out/'inputs'; inputs.mkdir(); work=out/'pubAutoTree_work'; work.mkdir(); res=work/'out_result'
    for g in gids: fa_write(inputs/(g+'.fasta'),db.select('contig','id seq',genome=g))
    qlist=out/'query_list.txt'; qlist.write_text(''.join(str((inputs/(g+'.fasta')).resolve())+'\n' for g in gids))
    env=os.environ.copy(); env['PUBAUTOTREE_PROGRAM_CONFIG']=str(Path(a.config).resolve())
    env['GCLUSTER_HOME']=str(ROOT); env['PUBAUTOTREE_HOME']=str(home)
    if runner.cfg.get('GTDBTK_DATA_PATH'): env['GTDBTK_DATA_PATH']=runner.cfg['GTDBTK_DATA_PATH']
    dump(out/'pubautotree_settings.json',{'home':str(home),'mode':mode_for(a),'method':getattr(a,'pubautotree_method',None) or {'pubautotree':'core','marker':'marker','ani':'tani'}[mode_for(a)],'alignment':getattr(a,'tree_alignment',None) or 'muscle','display':getattr(a,'tree_display',None) or 'original','profile':profile,'result':str(result),'input_genomes':len(gids),'tools':effective_needed(profile,precomputed is not None,a),'precomputed_core':str(precomputed) if precomputed else None})
    args=[runner.exe('perl'),home/'Tree_Pipeline.pl','-dir',inputs.resolve(),'-o',work.resolve(),'-r',res.resolve(),'-q',qlist.resolve(),'-m',a.threads,'-b','#'.join(profile),'-p','F' if precomputed else 'T']
    if precomputed: args.extend(['--precomputed-core-dir',Path(precomputed).resolve()])
    # Isolate cwd: no shared job intermediates in the distribution tree.
    try: runner.run(args,'pubautotree'+('_'+a.tree_run_label if getattr(a,'tree_run_label',None) else ''),cwd=work,env=env)
    except RuntimeError as exc:
        reason=res/'pipeline_failed_reason.txt'
        if reason.is_file() and reason.stat().st_size: raise RuntimeError('pubAutoTree: '+reason.read_text()[:2000]) from exc
        raise
    source=(res/result).resolve()
    if res.resolve() not in source.parents: raise ValueError('Invalid pubAutoTree result path')
    for errorfile in ('pipeline_failed_reason.txt','main_tree_unavailable_reason.txt'):
        p=res/errorfile
        if p.is_file() and p.stat().st_size:
            if errorfile=='main_tree_unavailable_reason.txt':
                from gcluster.phylogeny.tree import TreeUnavailable
                raise TreeUnavailable(p.read_text()[:2000])
            raise RuntimeError('pubAutoTree: '+p.read_text()[:2000])
    if not source.is_file() or not source.stat().st_size: raise RuntimeError('pubAutoTree did not produce the configured tree: '+str(source))
    shutil.copyfile(source,out/'genome_tree_original.nwk')
    filtered=res/'raxml_workplace_CF/filteredtree.raxml.support'
    if filtered.is_file() and filtered.stat().st_size:
        shutil.copyfile(filtered,out/'genome_tree_filtered.nwk')
    if getattr(a,'tree_display',None)=='filtered':
        if not filtered.is_file() or not filtered.stat().st_size:
            from gcluster.phylogeny.tree import TreeUnavailable
            reason=res/'ClonalFrameML_result/skip_filtered_tree_reason.txt'
            raise TreeUnavailable('Requested filtered tree unavailable: '+(reason.read_text()[:1500] if reason.is_file() else 'no filtered tree output'))
        source=filtered
    shutil.copyfile(source,dest)
