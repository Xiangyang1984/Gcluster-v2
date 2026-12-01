"""Single source of truth for CLI, web form, preflight and scope selection."""
from dataclasses import dataclass
from pathlib import Path
@dataclass(frozen=True)
class Engine:
    label: str
    scopes: tuple
    tools: tuple = ()
    resources: tuple = ()
    web: bool = True
    note: str = ''
BOTH=('local','global'); GLOBAL=('global',)
ENGINES={
 'mmseqs2':Engine('MMseqs2',BOTH,('MMSEQS',)),
 'linclust':Engine('MMseqs2 Linclust',BOTH,('MMSEQS',)),
 'orthomcl':Engine('Built-in database-free OrthoMCL',BOTH,('PERL','MCL')),
 'diamond-mcl':Engine('DIAMOND + MCL',BOTH,('DIAMOND','MCL')),
 'proteinortho':Engine('Proteinortho6',GLOBAL,('PROTEINORTHO',)),
 'orthofinder3':Engine('OrthoFinder 3',GLOBAL,('ORTHOFINDER',)),
 'roary':Engine('Roary',GLOBAL,('ROARY',)),
 'panaroo':Engine('Panaroo',GLOBAL,('PANAROO',)),
 'panta':Engine('PanTA',GLOBAL,('PANTA',)),
 'sonicparanoid':Engine('SonicParanoid',GLOBAL,('SONICPARANOID',)),
 'fastoma':Engine('FastOMA',GLOBAL,('NEXTFLOW',),('FASTOMA_WORKFLOW','FASTOMA_SPECIES_TREE','FASTOMA_OMAMER_DB'),note='Requires compatible species tree and OMAmer model'),
 'panacota':Engine('PanACoTA (external adapter)',GLOBAL,('PANACOTA_ADAPTER',),note='Administrator-supplied adapter'),
 'external':Engine('Custom external engine',BOTH,('FAMILY_ADAPTER',),note='Administrator-supplied adapter'),
 'import':Engine('Import gene/family TSV',BOTH,web=False),
 'exact':Engine('Exact protein matching (test only)',BOTH,web=False),
}
def resolve_scope(tool,scope):
    e=ENGINES[tool]
    if scope=='auto': return e.scopes[0]
    if scope not in e.scopes:
        raise ValueError(f'{tool} requires {" or ".join(e.scopes)} scope; use --cluster-scope auto or global. Global families are projected onto the displayed regions.')
    return scope


def scope_description(tool, scope):
    """Return a user-facing, engine-aware description of the actual input scope."""
    if scope == 'local':
        return ('Cluster proteins extracted from all displayed GOI contexts (anchor and flank CDS); '
                'each gene ID is included once even if it occurs in overlapping contexts. '
                'Distinct gene IDs are retained even when their amino-acid sequences are identical.')
    if scope == 'global':
        return ('Cluster all prepared protein-coding genes from valid input genomes, then project '
                'the resulting family memberships onto the extracted GOI contexts.')
    raise ValueError('Unresolved cluster scope: ' + str(scope))


def scope_input_label(scope):
    return ('context-derived proteins (GOI anchors + flanking CDS)' if scope == 'local'
            else 'all prepared genome proteins; memberships projected to contexts')

def requirements(tool,backend='diamond'):
    e=ENGINES[tool]
    return e.tools+(('BLASTP','MAKEBLASTDB') if tool=='orthomcl' and backend=='blastp' else ('DIAMOND',) if tool=='orthomcl' else ())

def check_engine(runner,tool,backend='diamond',probe=False):
    for key in requirements(tool,backend):
        (runner.probe if probe else runner.argv)(key)
    for key in ENGINES[tool].resources:
        if not runner.cfg.get(key) or not Path(runner.cfg[key]).is_file(): raise ValueError('Missing configured file '+key)
    return True
