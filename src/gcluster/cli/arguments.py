"""Command-line arguments and validation."""
import argparse, os
from pathlib import Path
from gcluster.core.common import ROOT
from gcluster import __version__ as VERSION
from gcluster.homology.registry import ENGINES, resolve_scope
TOOLS = list(ENGINES)
METHODS = ['structure', 'dice', 'nucleotide', 'protein', 'hybrid'] + [str(i) for i in range(1, 11)]

HELP = {
'genomes':'Directory containing input genome files (FASTA, GenBank, embedded-FASTA GFF3)', 'query':'GOI reference FASTA, one or more homologous sequences', 'out':'Result directory; run creates a new directory when omitted', 'threads':'Maximum threads for external analysis tools', 'config':'Unified executable and resource path configuration', 'accessions':'File with one versioned public assembly accession per line', 'max_db_genomes':'Maximum number of public genomes selected', 'query_type':'Reference sequence alphabet; auto detects it', 'target_map':'TSV mapping reference IDs to target families', 'genetic_code':'NCBI translation table number', 'prodigal_mode':'Gene prediction mode for isolated genomes or metagenomic contigs', 'search_tool':'GOI search backend (exact is intended for testing)', 'identity':'Minimum alignment identity to the reference (%%)', 'query_coverage':'Minimum reference coverage (%%)', 'subject_coverage':'Minimum candidate coverage (%%)', 'partial_coverage':'Minimum coverage for partial candidate hits, percent', 'evalue':'Maximum search E-value', 'hmm':'Optional profile HMM for GOI verification', 'erast_top':'Number of ERAST candidates to retain', 'erast_max_pairs':'Maximum ERAST query/candidate pairs', 'negative_score_ratio':'Competitor-to-target bit score ratio cutoff', 'hmm_evalue':'Maximum HMM verification E-value', 'rescue':'Enable or disable nucleotide rescue of missed GOIs', 'hit_mode':'Which valid GOI copies generate contexts; distribution retains all calls', 'flank_genes':'Number of genes per side of GOI', 'upstream_genes':'Override upstream gene count', 'downstream_genes':'Override downstream gene count', 'flank_bp':'Use nucleotide window of this size per side instead of gene count', 'upstream_bp':'Override upstream nucleotide window', 'downstream_bp':'Override downstream nucleotide window', 'cluster_tool':'Homology inference engine; use check --homology for availability', 'cluster_scope':'Unified input scope: auto uses the engine preferred scope (local for region-capable engines, global for whole-genome-only engines); local clusters extracted context proteins; global clusters all prepared proteins then projects families onto contexts.', 'family_identity':'Minimum family clustering identity, percent where supported', 'family_coverage':'Minimum family clustering coverage, percent where supported', 'inflation':'MCL inflation parameter', 'family_file':'Existing family membership file for import', 'orthomcl_search':'Search backend for database-free OrthoMCL', 'orthomcl_cutoff':'OrthoMCL v1-compatible cutoff: E-value,identity,shorter-protein coverage,minimum alignment length', 'orthofinder_mode':'MCL-only or phylogenetic OrthoFinder inference', 'functional_annotation':'Select ARG, VF, both, or disable functional analysis; ARG caller is chosen separately', 'arg_tool':'ARG caller: original AMRG_TOOL (default), optional NCBI AMRFinderPlus, or none', 'functional_scope':'Analyze only genes in displayed contexts (local) or all prepared CDS (global)', 'amrg_arg_cutoff':'AMRG_TOOL ARG cutoff: evalue,identity,coverage,minimum alignment length', 'amrg_vf_cutoff':'AMRG_TOOL VFDB cutoff: evalue,identity,coverage,minimum alignment length', 'functional_extract_fasta':'Extract nucleotide FASTA files for AMRG_TOOL ARG/VF hits', 'tree':'Tree engine: none, similarity (GOI context dendrogram, not host phylogeny), iqtree2 (native; core alias), import (Newick), pubAutoTree (choose core, marker or tani with --pubautotree-method); marker/ani are legacy aliases', 'tree_file':'User-provided host Newick tree', 'core_percent':'Minimum occupancy for core gene inference, percent', 'similarity_method':'1–6: family composition; 7–9: order/adjacency; structure/10: composite; nucleotide: global DNA edit similarity; protein: matched protein edit similarity; hybrid: mean of DNA and structure', 'similarity_statistics':'Additional independent metrics: comma-separated composition,structure,nucleotide,protein,hybrid; or all/selected', 'similarity_output':'Auto matrix below cap, full requires exact matrix, summary skips matrix', 'max_similarity_types':'Maximum unique keys for exact structural pair comparisons', 'max_matrix_regions':'Maximum full matrix dimension', 'similarity_samples':'Maximum random pair observations above exact cap', 'seed':'Random seed for sampling and reproducibility', 'max_sequence_types':'Additional exact comparison cap for nucleotide/protein/hybrid', 'sequence_samples':'Maximum random pair observations for sequence metrics above cap', 'sort':'Display order (auto prefers host tree; similarity uses context clustering)', 'collapse':'Display grouping (auto: structure for structural metrics, none for sequence metrics)', 'collapse_threshold':'Minimum complete-linkage similarity for approximate collapse (0–1)', 'page_size':'Maximum representative rows per figure page', 'color_mode':'Family color strategy', 'color_config':'Figure style configuration file', 'palette':'RGB palette file', 'family_colors':'TSV mapping family IDs to explicit colors', 'min_family_color_frequency':'Minimum extracted flank family frequency for automatic coloring, percent', 'color_frequency_unit':'Color frequency denominator: extracted regions or genomes represented by those regions (non-anchor genes only)', 'type':'Sequence format/type to export', 'output':'Destination FASTA for export', 'tools':'Executable configuration keys to check', 'host':'Loopback service address', 'port':'HTTP listening port', 'jobs':'Private service job directory', 'max_upload_mb':'Maximum HTTP upload size in MiB', 'max_queued_jobs':'Maximum queued/running jobs',
**{k:'Select the '+k+' ID for export' for k in ('gene','family','region','gct','genome')}
}
HELP.update({
    'similarity_scope':'representatives: compare one representative per GCT, including partial contexts; complete-regions: legacy all-complete-region comparison',
    'similarity_order':'Order GCT representatives by mean similarity (high to low) or average-linkage cluster leaves',
    'display_mode':'all: every extracted region; representatives: one row per GCT with member count; top: most abundant N GCT representatives',
    'display_top':'Number of most abundant GCT representatives in top display mode',
    'gct_limit':'Maximum GCTs in the separate representative overview; 0 means all',
    'similarity_tree_display':'Show only GCT representatives in context dendrogram, or expand all member regions',
    'color_singletons':'Allow singleton flank families to receive colors',
})
class HelpfulParser(argparse.ArgumentParser):
    def __init__(self,*args,**kwargs):
        kwargs.setdefault('formatter_class',argparse.ArgumentDefaultsHelpFormatter)
        super().__init__(*args,**kwargs)
    def format_help(self):
        for action in self._actions:
            if action.help is None: action.help=HELP.get(action.dest,action.dest.replace('_',' ').capitalize())
        return super().format_help()

def ppath(v):
    return Path(v).expanduser().resolve()

def add_render(p, defaults=True):
    p.add_argument('--sort', choices=['auto', 'genome', 'phylogeny', 'similarity', 'frequency', 'reference', 'custom'], default='auto' if defaults else None)
    p.add_argument('--collapse', choices=['auto', 'none', 'composition', 'structure', 'sequence', 'approximate'], default='auto' if defaults else None)
    p.add_argument('--reference-region', default=None, help='Region ID for reference similarity sorting')
    p.add_argument('--custom-order', type=ppath, default=None, help='One region ID per line')
    p.add_argument('--collapse-threshold', type=float, default=0.95 if defaults else None)
    p.add_argument('--page-size', type=int, default=100 if defaults else None)
    p.add_argument('--display-mode', choices=['auto','all','representatives','top'], default='auto' if defaults else None,
                   help='all: every region; representatives: one row per GCT; top: top-abundance GCT representatives')
    p.add_argument('--display-top', type=int, default=20 if defaults else None,
                   help='Number of GCT representatives in --display-mode top')
    p.add_argument('--gct-limit', type=int, default=50 if defaults else None,
                   help='GCT count in the independent representative overview; 0 means all')
    p.add_argument('--similarity-tree-display', choices=['representatives','all'],
                   default='representatives' if defaults else None,
                   help='Context dendrogram rows: one representative per GCT or all GCT members')
    p.add_argument('--legend', choices=['all','separate','none'], default='all' if defaults else None, help='all: embed page families in main figures; separate: standalone legend only; none: no legend graphics')
    p.add_argument('--figure-formats', default='svg' if defaults else None, help='Comma-separated svg,png,pdf; optional CairoSVG for png/pdf')
    p.add_argument('--color-mode', choices=['palette', 'auto', 'custom', 'none', 'distinct', 'colorblind'])
    p.add_argument('--color-config', type=ppath)
    p.add_argument('--palette', type=ppath)
    p.add_argument('--family-colors', type=ppath)
    p.add_argument('--min-family-color-frequency', type=float)
    p.add_argument('--color-frequency-unit', choices=['region', 'genome','all-genomes'])
    p.add_argument('--color-selection',choices=['all','threshold','top','auto','custom','none'],help='Selection policy (config default: auto); all removes cap, keeps explicit thresholds')
    p.add_argument('--color-strategy',choices=['frequency','adjacency'],help='Allocation strategy (config default: frequency); adjacency optimizes palette/distinct colors')
    for key,default,desc in [('gene-count',2,'distinct flank gene IDs'),('region-count',0,'extracted regions'),('genome-count',0,'distinct genomes'),('region-percent',0,'percentage of extracted regions'),('genome-percent',0,'percentage of selected genome denominator')]:
        p.add_argument('--min-color-'+key,'--color-min-'+key,dest='min_color_'+key.replace('-','_'),
                       type=float if key.endswith('percent') else int,
                       help=f'Minimum {desc} (config default: {default}); thresholds combine with AND')
    p.add_argument('--max-colored-families','--color-max-families',dest='max_colored_families',type=int,
                   help='Maximum ordinary automatically colored homologous families (config default: 30); 0 means unlimited except auto; explicit overrides/highlights exempt')
    p.add_argument('--color-singletons',action=argparse.BooleanOptionalAction,default=False if defaults else None,
                   help='Color singleton flank families too (default: keep singletons neutral)')
    p.add_argument('--genome-frequency-denominator',choices=['represented','all'],help='Genome percentage denominator (config default: represented; all-genomes legacy unit forces all)')
    p.add_argument('--highlight-genes',help='Comma-separated exact gene names, locus/IDs or functional labels; prioritize matching flank families')
    p.add_argument('--legend-label',choices=['family','counts','gene','product'],help='Legend label style (config default: counts); representative gene or product is descriptive, not a family annotation')
    p.add_argument('--legend-function',action=argparse.BooleanOptionalAction,default=False if defaults else None,help='Append the flank-family consensus function to each family legend entry; when enabled, uncolored families are listed individually too (default: off)')
    p.add_argument('--highlight-families',help='Comma-separated extracted family IDs; prioritize independent of thresholds')

def add_similarity(p, defaults=True):
    for flag, kw in [('--similarity-method', dict(choices=METHODS, default='structure')),
                     ('--similarity-output', dict(choices=['auto', 'full', 'summary'], default='auto')),
                     ('--max-similarity-types', dict(type=int, default=1500)),
                     ('--max-matrix-regions', dict(type=int, default=2000)),
                     ('--similarity-samples', dict(type=int, default=100000)),
                     ('--seed', dict(type=int, default=42)),
                     ('--similarity-statistics', dict(default='composition,structure')),
                     ('--max-sequence-types', dict(type=int, default=200)),
                     ('--sequence-samples', dict(type=int, default=2000)),
                     ('--similarity-scope', dict(choices=['representatives','complete-regions'], default='representatives')),
                     ('--similarity-order', dict(choices=['mean','cluster'], default='mean'))]:
        if not defaults:
            kw['default'] = None
        p.add_argument(flag, **kw)

def add_pubautotree(p):
    from gcluster.phylogeny.pubautotree import OPTION_CHOICES
    helps={'pubautotree_method':'pubAutoTree method: core (default), marker (GTDB markers), tani (tANI)', 'tree_sequence':'Core alignment alphabet (default from profile: protein)', 'tree_sites':'All aligned sites or nucleotide SNPs (profile default: all)', 'tree_recombination':'Core nucleotide recombination filtering (profile default: none)', 'tree_model_selection':'Model selection backend (profile default: custom)', 'tree_alignment':'Core alignment method (default muscle; codon uses MAFFT protein-guided CDS alignment)', 'tree_display':'Select original (default) or recombination-filtered tree for display', 'tree_taxonomy':'Run optional GTDB taxonomy (profile default: no)', 'tree_marker_infer':'Optional separate GTDB inference (profile default: no)'}
    for k,choices in OPTION_CHOICES.items(): p.add_argument('--'+k.replace('_','-'),type=(lambda x: {'snp':'core','gene':'marker','ani':'tani'}.get(x.lower(),x.lower())) if k=='pubautotree_method' else str.lower,choices=choices,help=helps[k])
    p.add_argument('--pubautotree-additional-methods',help='Optional comma-separated other methods (core,marker,tani); each uses its own configured profile, primary controls main display')
    p.add_argument('--tree-model',help='Custom substitution model or auto (LG+G protein, GTR+G DNA); overrides profile')
    p.add_argument('--pubautotree-profile',help='Optional original 16-field # separated profile; explicit typed options override it; method must match')

def add_native_tree(p):
    p.add_argument('--native-tree-sequence',choices=['protein','nucleotide'],help='IQ-TREE2 alignment alphabet (config default: protein)')
    p.add_argument('--native-tree-alignment',choices=['mafft','muscle','codon'],help='IQ-TREE2 alignment backend (config default: mafft); codon requires nucleotide')
    p.add_argument('--native-tree-model',help='IQ-TREE2 model (config default: MFP / ModelFinder Plus)')
    p.add_argument('--native-tree-bootstrap',type=int,help='IQ-TREE2 ultrafast bootstrap replicates: 0 or >=1000 (config default: 0)')


def parser():
    p = HelpfulParser(prog='perl Gcluster.pl', formatter_class=argparse.ArgumentDefaultsHelpFormatter, description='Gcluster v3: gene-centric genomic context analysis', epilog='Commands: run (default), recluster, plot, similarity, export, check, serve. All paths configured in program_paths.conf.')
    p.add_argument('--version', action='version', version=VERSION)
    sub = p.add_subparsers(dest='command', required=True, parser_class=HelpfulParser)
    r = sub.add_parser('run', help='One-click analysis')
    r.add_argument('-d', '--genomes', type=ppath)
    r.add_argument('-db', '--query', type=ppath, required=True)
    r.add_argument('-o', '--out', type=ppath)
    r.add_argument('-t', '--threads', type=int, default=min(os.cpu_count() or 1, 16))
    r.add_argument('--config', type=ppath, default=ROOT / 'program_paths.conf')
    r.add_argument('--accessions', type=ppath)
    r.add_argument('--taxon', help='Exact scientific name or lineage term in configured GenomicDB index')
    r.add_argument('--max-db-genomes', type=int, default=10000)
    r_input = r.add_argument_group('GOI detection and annotation')
    r_input.add_argument('--query-type', choices=['auto', 'protein', 'nt'], default='auto')
    r_input.add_argument('--target-map', type=ppath)
    r_input.add_argument('--genetic-code', type=int, default=11)
    r_input.add_argument('--include-rna', action='store_true', help='Include annotated RNA features in context windows; not protein-clustered')
    r_input.add_argument('--annotation-mode', choices=['auto', 'prodigal', 'fill-missing'], default='auto', help='auto: reuse existing CDS for an entire annotated genome; prodigal: predict all CDS anew; fill-missing: predict only contigs without CDS (legacy)')
    r_input.add_argument('--prodigal-mode', choices=['single', 'meta'], default='meta', help='Prodigal mode when gene prediction is needed; does not force reannotation')
    r_input.add_argument('--search-tool', choices=['diamond', 'blastp', 'exact'], default='diamond')
    r_input.add_argument('--identity', type=float, default=40)
    r_input.add_argument('--query-coverage', type=float, default=80)
    r_input.add_argument('--subject-coverage', type=float, default=80)
    r_input.add_argument('--partial-coverage', type=float, default=30)
    r_input.add_argument('--evalue', type=float, default=1e-10)
    r_input.add_argument('--hmm', type=ppath)
    r_input.add_argument('--erast-advisory', action='store_true', help='Run optional ERAST ranking; evidence only')
    r_input.add_argument('--erast-top', type=int, default=20)
    r_input.add_argument('--erast-max-pairs', type=int, default=10000000)
    r_input.add_argument('--negative-reference', type=ppath, help='Protein FASTA of competing non-target homologs')
    r_input.add_argument('--negative-score-ratio', type=float, default=1.0)
    r_input.add_argument('--metadata', type=ppath, help='TSV name, taxonomy, habitat; optional lineage metadata')
    r_input.add_argument('--hmm-evalue', type=float, default=1e-05)
    r_input.add_argument('--rescue', dest='rescue', action='store_true', default=True)
    r_input.add_argument('--no-rescue', dest='rescue', action='store_false')
    r_input.add_argument('--hit-mode', choices=['all', 'best', 'unique'], default='all')
    r_region = r.add_argument_group('Context extraction')
    r_region.add_argument('--flank-genes', type=int, default=15)
    r_region.add_argument('--upstream-genes', type=int)
    r_region.add_argument('--downstream-genes', type=int)
    r_region.add_argument('--flank-bp', type=int)
    r_region.add_argument('--upstream-bp', type=int)
    r_region.add_argument('--downstream-bp', type=int)
    r_family = r.add_argument_group('Homologous gene families')
    r_family.add_argument('--cluster-scope', choices=['auto', 'local', 'global'], default='auto', help='Unified analysis scope: auto uses the engine preferred scope; local clusters extracted GOI-context proteins; global clusters all prepared genome proteins and projects memberships onto contexts')
    r_family.add_argument('--cluster-tool', choices=TOOLS, default='mmseqs2')
    r_family.add_argument('--family-identity', type=float, default=None,
                          help='Optional family identity override (percent); omitted uses engine default; not used by OrthoMCL')
    r_family.add_argument('--family-coverage', type=float, default=None,
                          help='Optional family coverage override (percent); omitted uses engine default; not used by OrthoMCL')
    r_family.add_argument('--family-evalue', type=float, help='Independent DIAMOND+MCL search E-value (default 1e-5); not GOI E-value')
    r_family.add_argument('--inflation', type=float, default=1.5)
    r_family.add_argument('--family-file', type=ppath)
    r_family.add_argument('--orthomcl-search', choices=['blastp', 'diamond'], default='diamond')
    r_family.add_argument('--orthomcl-cutoff', default='1e-5,0,50,0',
                          help='OrthoMCL cutoff in legacy v1 order: evalue,identity,coverage,min_alignment_length (default: 1e-5,0,50,0)')
    r_family.add_argument('--orthofinder-mode', choices=['mcl', 'phylogenetic'], default='phylogenetic')
    r_func = r.add_argument_group('ARG and virulence-factor analysis (AMRG_TOOL / optional AMRFinderPlus)')
    r_func.add_argument('--functional-annotation', choices=['none','arg','vf','all'], default='none', help='none: disable; arg: ARG only; vf: VF only; all: ARG plus VF')
    r_func.add_argument('--arg-tool', choices=['amrg','amrfinder','none'], default='amrg', help='ARG backend: original AMRG_TOOL (default) or optional NCBI AMRFinderPlus; VF always uses AMRG_TOOL')
    r_func.add_argument('--functional-scope', choices=['local','global'], default='local', help='local: CDS in extracted contexts; global: all prepared CDS')
    r_func.add_argument('--amrg-arg-cutoff', help='AMRG_TOOL ARG cutoff evalue,identity,coverage,min-alignment-length; config default 1e-5,90,90,30')
    r_func.add_argument('--amrg-vf-cutoff', help='AMRG_TOOL VFDB cutoff evalue,identity,coverage,min-alignment-length; config default 1e-5,70,90,30')
    r_func.add_argument('--functional-extract-fasta', action='store_true', help='Ask AMRG_TOOL to extract nucleotide FASTA sequences for filtered ARG/VF hits')
    r_tree = r.add_argument_group('Tree analysis and host phylogeny')
    r_tree.add_argument('--tree', type=str.lower, choices=['none', 'core', 'iqtree2', 'pubautotree', 'import', 'similarity', 'marker', 'ani'], default='none')
    add_pubautotree(r_tree)
    add_native_tree(r_tree)
    r_tree.add_argument('--tree-file', type=ppath)
    r_tree.add_argument('--core-percent', type=float, default=95, help='Minimum single-copy core occupancy (percent); overrides legacy profile field 8')
    from gcluster.homology.shared_families import TREE_TOOLS
    r_tree.add_argument('--tree-family-source', choices=['auto','shared','independent'], default='auto', help='auto: reuse compatible global families, otherwise cluster globally; shared: require reuse; independent: separate global clustering using prepared annotation')
    r_tree.add_argument('--tree-cluster-tool', choices=TREE_TOOLS, default='auto', help='Core tree family engine; auto uses the selected Gcluster family engine and its parameters; all global-capable engines are accepted')
    add_similarity(r.add_argument_group('Context similarity'))
    add_render(r.add_argument_group('Rendering and color configuration'))
    for command in ('plot', 'similarity'):
        q = sub.add_parser(command)
        q.add_argument('-o', '--out', type=ppath, required=True)
        add_render(q, False)
        add_similarity(q, False)
        q.add_argument('--config', type=ppath)
    q = sub.add_parser('recluster', help='Reinfer homologous protein families from saved annotations without rerunning genome preparation or GOI detection')
    q.add_argument('-o','--out',type=ppath,required=True)
    q.add_argument('--config',type=ppath)
    q.add_argument('-t','--threads',type=int)
    q.add_argument('--cluster-scope',choices=['auto','local','global'],help='Unified analysis scope: auto uses the engine preferred scope; local clusters extracted GOI-context proteins; global clusters all prepared genome proteins and projects memberships onto contexts')
    q.add_argument('--cluster-tool',choices=TOOLS)
    q.add_argument('--family-identity',type=float)
    q.add_argument('--family-coverage',type=float)
    q.add_argument('--family-evalue',type=float)
    q.add_argument('--family-native-defaults',action='store_true',help='Reset saved family thresholds/backend/mode to new defaults before applying explicit overrides')
    q.add_argument('--inflation',type=float)
    q.add_argument('--family-file',type=ppath)
    q.add_argument('--orthomcl-search',choices=['blastp','diamond'])
    q.add_argument('--orthomcl-cutoff',help='OrthoMCL cutoff: evalue,identity,coverage,min_alignment_length; defaults to original Gcluster v1 values 1e-5,0,50,0')
    q.add_argument('--orthofinder-mode',choices=['mcl','phylogenetic'])
    add_render(q,False)
    add_similarity(q,False)
    e = sub.add_parser('export')
    e.add_argument('-o', '--out', type=ppath, required=True)
    sel = e.add_mutually_exclusive_group(required=True)
    for k in ('gene', 'family', 'region', 'gct', 'genome'):
        sel.add_argument('--' + k)
    e.add_argument('--type', choices=['faa', 'fna', 'region', 'genome'], default='faa')
    e.add_argument('--output', type=ppath, required=True)
    c = sub.add_parser('check')
    c.add_argument('--config', type=ppath, default=ROOT / 'program_paths.conf')
    c.add_argument('--tree', type=str.lower, choices=['core','iqtree2','pubautotree','similarity','marker','ani'], help='Check dependencies for the selected tree mode')
    add_pubautotree(c)
    add_native_tree(c)
    c.add_argument('--core-percent',type=float,default=95)
    c.add_argument('--tree-cluster-tool', choices=TREE_TOOLS, default='auto', help='Check the specified core-tree family engine instead of the default')
    c.add_argument('--orthomcl-search', choices=['blastp','diamond'], default='diamond', help='Search backend for OrthoMCL dependency check')
    c.add_argument('--homology', action='store_true', help='Check every homology engine and report availability')
    c.add_argument('--functional', action='store_true', help='Check AMRG_TOOL ARG/VF dependencies and/or the selected optional AMRFinderPlus ARG backend')
    c.add_argument('--arg-tool', choices=['amrg','amrfinder','none'], default='amrg', help='ARG backend to check; VF remains AMRG_TOOL')
    c.add_argument('--tools', nargs='+', default=['python', 'perl', 'prodigal', 'diamond', 'blastn', 'makeblastdb', 'mmseqs', 'tblastn'])
    s = sub.add_parser('serve')
    s.add_argument('--config', type=ppath, default=ROOT / 'program_paths.conf')
    s.add_argument('--host', default='127.0.0.1')
    s.add_argument('--port', type=int, default=8080)
    s.add_argument('--jobs', type=ppath, required=True)
    s.add_argument('--threads', type=int, default=min(os.cpu_count() or 1, 16))
    s.add_argument('--max-upload-mb', type=int, default=512)
    s.add_argument('--max-queued-jobs', type=int, default=8)
    examples={
        'run':'perl Gcluster.pl -d genomes -db goi.faa --sort similarity --similarity-method nucleotide',
        'plot':'perl Gcluster.pl plot -o result --sort similarity --collapse none',
        'similarity':'perl Gcluster.pl similarity -o result --similarity-method protein --sort similarity',
        'recluster':'perl Gcluster.pl recluster -o result --cluster-scope local --cluster-tool mmseqs2 -t 30',
        'export':'perl Gcluster.pl export -o result --region R00000001 --type region --output region.fna',
        'check':'perl Gcluster.pl check --homology',
        'serve':'perl Gcluster.pl serve --jobs jobs --port 8080'}
    for k,v in examples.items(): sub.choices[k].epilog='Example: '+v
    return p

def validate_similarity(a):
    v=getattr(a,'similarity_statistics',None)
    if v is not None and v not in ('all','selected') and (not v or not set(v.split(',')) <= {'composition','structure','nucleotide','protein','hybrid'}):
        raise ValueError('Invalid --similarity-statistics; use selected, all or comma-separated named metrics')
    for k in ('max_sequence_types','sequence_samples'):
        v=getattr(a,k,None)
        if v is not None and v<1: raise ValueError(k+' must be positive')
    if getattr(a,'similarity_scope',None) not in (None,'representatives','complete-regions'):
        raise ValueError('Invalid --similarity-scope')
    if getattr(a,'similarity_order',None) not in (None,'mean','cluster'):
        raise ValueError('Invalid --similarity-order')
    if getattr(a,'collapse',None)=='auto':
        a.collapse='none' if a.similarity_method in ('nucleotide','protein','hybrid') else 'structure'

def validate(a):
    validate_similarity(a)
    from gcluster.visualization.colors import resolve_style
    resolve_style(a)
    for k in ('threads', 'page_size', 'max_similarity_types', 'max_matrix_regions', 'similarity_samples', 'max_db_genomes', 'erast_top', 'erast_max_pairs'):
        if hasattr(a, k) and getattr(a, k) is not None and (getattr(a, k) < 1):
            raise ValueError(k + ' must be positive')
    if getattr(a,'display_top',None) is not None and a.display_top<1: raise ValueError('--display-top must be >=1')
    if getattr(a,'gct_limit',None) is not None and a.gct_limit<0: raise ValueError('--gct-limit must be >=0')
    if getattr(a,'display_mode',None) in ('representatives','top') and getattr(a,'sort',None)=='phylogeny':
        raise ValueError('--display-mode representatives/top cannot be combined with --sort phylogeny')
    for k in ('identity', 'query_coverage', 'subject_coverage', 'partial_coverage', 'family_identity', 'family_coverage', 'core_percent'):
        if getattr(a, k, None) is not None and (not 0 < getattr(a, k) <= 100):
            raise ValueError(k + ' must be in (0,100]')
    for k in ('flank_genes', 'upstream_genes', 'downstream_genes', 'flank_bp', 'upstream_bp', 'downstream_bp'):
        if hasattr(a, k) and getattr(a, k) is not None and (getattr(a, k) < 0):
            raise ValueError(k + ' cannot be negative')
    if hasattr(a, 'flank_bp'):
        if a.flank_bp is None and (a.upstream_bp is not None or a.downstream_bp is not None):
            if a.upstream_bp is None or a.downstream_bp is None:
                raise ValueError('Specify --flank-bp or both asymmetric bp options')
            a.flank_bp = 0
        if a.flank_bp is not None and (a.upstream_genes is not None or a.downstream_genes is not None):
            raise ValueError('Do not mix bp and gene flank modes')
        if a.partial_coverage > min(a.query_coverage, a.subject_coverage):
            raise ValueError('partial coverage exceeds full hit cutoff')
        if a.evalue <= 0 or a.hmm_evalue <= 0 or a.inflation <= 1 or (a.family_evalue is not None and not 0 < a.family_evalue < float('inf')):
            raise ValueError('Invalid evalue/inflation')
        if a.functional_annotation in ('arg','all') and a.arg_tool == 'none': raise ValueError('ARG analysis was requested but --arg-tool none was selected')
        for cutoff_name in ('amrg_arg_cutoff','amrg_vf_cutoff'):
            cutoff=getattr(a,cutoff_name,None)
            if cutoff is not None:
                parts=cutoff.split(',')
                if len(parts)!=4 or float(parts[0])<=0 or not 0<float(parts[1])<=100 or not 0<float(parts[2])<=100 or int(parts[3])<1:
                    raise ValueError(cutoff_name+' must be evalue,identity,coverage,min_alignment_length')
        a.cluster_scope_requested = getattr(a, 'cluster_scope', 'auto') or 'auto'
        a.cluster_scope = resolve_scope(a.cluster_tool,a.cluster_scope)
        if a.cluster_tool == 'orthomcl' or getattr(a, 'tree_cluster_tool', 'auto') == 'orthomcl':
            from gcluster.homology.orthomcl_engine import normalize_orthomcl_cutoff
            a.orthomcl_cutoff = normalize_orthomcl_cutoff(getattr(a, 'orthomcl_cutoff', None))
        if a.search_tool == 'exact' and a.rescue:
            raise ValueError('Exact test mode requires --no-rescue')
        from gcluster.phylogeny.pubautotree import normalize_tree,has_core
        normalize_tree(a)
        if not has_core(a) and (a.tree_family_source!='auto' or a.tree_cluster_tool!='auto'):
            raise ValueError('Tree family options require a core-gene tree')
        from gcluster.phylogeny.native import FIELDS
        if a.tree!='core' and any(getattr(a,k,None) is not None for k in FIELDS):
            raise ValueError('Native tree options require --tree iqtree2 (or core)')
        if a.tree_file and a.tree not in ('none','import'):
            raise ValueError('--tree-file requires --tree import or no explicit tree engine')
        if a.tree=='import' and not a.tree_file:
            raise ValueError('--tree import requires --tree-file')
        if a.tree_file:
            if not a.tree_file.is_file(): raise ValueError('Newick tree file does not exist')
            a.tree='import'
    if getattr(a, 'collapse_threshold', None) is not None and (not 0 < a.collapse_threshold <= 1):
        raise ValueError('collapse threshold must be in (0,1]')
    if getattr(a,'tree',None)=='similarity' and a.sort=='phylogeny':
        raise ValueError('--tree similarity uses region IDs, not host genomes; use --sort similarity')
    if a.sort == 'auto':
        a.sort = 'similarity' if getattr(a,'tree',None)=='similarity' else 'phylogeny' if getattr(a, 'tree_file', None) or getattr(a, 'tree', 'none') != 'none' else 'genome'
RENDER_FIELDS = ('sort', 'collapse', 'reference_region', 'custom_order', 'collapse_threshold', 'page_size',
                 'display_mode','display_top','gct_limit','similarity_tree_display','legend','figure_formats',
                 'color_mode', 'color_config', 'palette', 'family_colors', 'min_family_color_frequency',
                 'color_frequency_unit', 'color_selection','color_strategy','min_color_gene_count',
                 'min_color_region_count','min_color_genome_count','min_color_region_percent',
                 'min_color_genome_percent','max_colored_families','color_singletons',
                 'genome_frequency_denominator','highlight_genes','highlight_families','legend_label','legend_function')
