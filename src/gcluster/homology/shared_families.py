"""Project-local full-genome family reuse, with explicit algorithm compatibility.
No cross-project cache or database. The prepared sequence store is immutable after
preparation; the manifest hashes record its content for this project's provenance.
"""
from dataclasses import dataclass
from copy import copy
from pathlib import Path
import json
import subprocess
from gcluster.core.common import dump, sha, read_tsv, tsv
from gcluster.homology.registry import ENGINES, check_engine
from gcluster.homology.families import cluster

TREE_TOOLS=('auto',)+tuple(k for k,e in ENGINES.items() if 'global' in e.scopes)
@dataclass
class Plan:
    tool: str
    args: object
    alphabet: str
    policy: str
    reuse: bool
    reason: str

def parameters(a,tool,alphabet='protein'):
    # Only parameters actually affecting each native algorithm are compared.
    keys={
        'mmseqs2':('family_identity','family_coverage'), 'linclust':('family_identity','family_coverage'),
        'diamond-mcl':('family_identity','family_coverage','inflation','family_evalue'),
        'orthomcl':('orthomcl_cutoff','inflation','orthomcl_search','threads'),
        'orthofinder3':('orthofinder_mode',), 'roary':('family_identity','genetic_code'),
        'panaroo':('family_identity','genetic_code'), 'panta':('family_identity','family_coverage','genetic_code'),
        'proteinortho':('family_identity','family_coverage'), 'sonicparanoid':(), 'exact':(),
    }.get(tool,('family_identity','family_coverage','inflation','family_evalue','orthomcl_search','orthofinder_mode','genetic_code'))
    result={'tool':tool,'alphabet':alphabet,**{k:getattr(a,k,None) for k in keys}}
    if tool=='import': result['import_sha256']=sha(a.family_file) if a.family_file else None
    return result

def plan(a,cfg):
    from gcluster.phylogeny.pubautotree import has_core
    if not has_core(a) or a.tree_file: return None
    policy=getattr(a,'tree_family_source','auto'); chosen=getattr(a,'tree_cluster_tool','auto'); b=copy(a); alphabet='protein'
    # The Gcluster registry is the sole family-engine selector. The old
    # pubAutoTree profile's Roary/OrthoFinder field is retained only for its
    # standalone legacy workflow, not for family selection in Gcluster.
    tool=a.cluster_tool if chosen=='auto' else chosen
    if tool=='import':
        if not a.family_file: raise ValueError('Tree family import requires --family-file')
        if a.cluster_scope=='local':
            raise ValueError('Local family import cannot establish global families; choose a global --tree-cluster-tool or import complete global membership')
    if tool not in TREE_TOOLS or tool=='auto': raise ValueError('Unsupported tree family engine: '+tool)
    if a.cluster_scope!='global': reason='context scope is local; host tree requires all valid genomes'
    elif tool!=a.cluster_tool: reason='context and tree clustering engines differ'
    elif parameters(a,a.cluster_tool)!=parameters(b,tool,alphabet): reason='clustering parameters or sequence alphabet differ'
    else: reason='matching global engine, parameters and prepared inputs'
    compatible=reason.startswith('matching')
    if policy=='shared' and not compatible: raise ValueError('--tree-family-source shared: '+reason+'; select a matching global engine or use auto')
    return Plan(tool,b,alphabet,policy,compatible and policy!='independent','independent requested' if policy=='independent' else reason)

def identity(db,prepared_dir):
    return {'genomes':db.valid_genomes(), 'protein_sha256':sha(prepared_dir/'all_proteins.faa'), 'cds_sha256':sha(prepared_dir/'all_CDS.fna'), 'gene_manifest_sha256':sha(prepared_dir/'gene_manifest.tsv')}

def engine_identity(runner,tool,a):
    from gcluster.homology.registry import requirements
    # A cache is only reused within one execution, with the same configured runner.
    # Capture command and direct executable stat, so a replaced executable is rejected.
    result={}
    for k in requirements(tool,a.orthomcl_search):
        argv=runner.argv(k); p=Path(argv[-1]); st=p.stat() if p.is_file() else None
        # Version output is best effort (some tools have no --version); reuse
        # remains strictly in-process and never trusts a previous job's cache.
        version='not reported'
        try:
            proc=subprocess.run(argv+['--version'],capture_output=True,text=True,timeout=5)
            if proc.returncode==0 and (proc.stdout or proc.stderr).strip(): version=(proc.stdout or proc.stderr).strip().splitlines()[0][:300]
        except (OSError,subprocess.TimeoutExpired): pass
        result[k]={'command':argv,'size':st.st_size if st else None,'mtime_ns':st.st_mtime_ns if st else None,'version':version}
    for k in ENGINES[tool].resources:
        p=Path(runner.cfg[k]); result[k]={'path':str(p.resolve()),'sha256':sha(p)}
    return result

def write_cache(db,folder,prepared_dir,runner,a):
    if a.cluster_scope!='global': return
    file=folder/'global_gene_families.tsv'
    if a.cluster_tool=='import':
        expected={g for g, in db.select('gene','id',where=lambda r:bool(r['aa']))}
        supplied=[r['gene'] for r in read_tsv(a.family_file)]
        if len(supplied)!=len(set(supplied)) or set(supplied)!=expected:
            raise ValueError('Imported tree families must explicitly cover every prepared protein exactly once')
    dump(folder/'family_cache.json',{'schema':1,'scope':'global','input':identity(db,prepared_dir),'parameters':parameters(a,a.cluster_tool),'executables':engine_identity(runner,a.cluster_tool,a),'membership_sha256':sha(file)})

def tree_mapping(db,out,runner,p,context_dir,prepared_dir):
    out.mkdir(parents=True,exist_ok=True)
    fingerprint=identity(db,prepared_dir)
    expected={'schema':1,'scope':'global','input':fingerprint,'parameters':parameters(p.args,p.tool,p.alphabet),'executables':engine_identity(runner,p.tool,p.args)}
    if p.reuse:
        manifest=json.loads((context_dir/'family_cache.json').read_text()); file=context_dir/'global_gene_families.tsv'
        if any(manifest.get(k)!=v for k,v in expected.items()) or manifest.get('membership_sha256')!=sha(file):
            raise ValueError('Global family cache failed input/parameter/executable/membership validation; refusing unsafe reuse')
        mapping={}
        for r in read_tsv(file):
            if r['gene'] in mapping: raise ValueError('Duplicate cached family member')
            if not r['family'].startswith('UNASSIGNED_'): mapping[r['gene']]=r['family']
        ids={g for g, in db.select('gene','id',where=lambda r:bool(r['aa']))}
        if set(mapping)!=ids: raise ValueError('Global family cache does not cover the prepared proteome')
        source='shared_global'
    else:
        check_engine(runner,p.tool,p.args.orthomcl_search,probe=True)
        if p.tool=='import':
            expected_ids={g for g, in db.select('gene','id',where=lambda r:bool(r['aa']))}
            supplied=[r['gene'] for r in read_tsv(p.args.family_file)]
            if len(supplied)!=len(set(supplied)) or set(supplied)!=expected_ids:
                raise ValueError('Imported tree families must explicitly cover every prepared protein exactly once')
        folder=out/'core_families'; mapping=cluster(db,folder,runner,p.args,'global',p.tool,False,sequence_kind=p.alphabet)
        file=folder/'family_members.tsv'; source='independent_global'
        dump(folder/'family_cache.json',{**expected,'membership_sha256':sha(file)})
    dump(out/'tree_family_provenance.json',{'source':source,'policy':p.policy,'reason':p.reason,'annotation_source':'01_Genomes (prepared once)','membership_file':str(file.relative_to(Path(context_dir).parent)),'membership_sha256':sha(file),**expected})
    return mapping
