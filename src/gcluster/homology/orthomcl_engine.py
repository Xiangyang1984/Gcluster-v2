"""Adapter for the original database-free OrthoMCL algorithm.

The default parameters intentionally reproduce the original Gcluster v1
OrthoMCL defaults (homologous_gene_cutoff=1e-5,0,50,0; MCL inflation=1.5).
Generic GOI-search and MMseqs2 family cutoffs are not reused here.
"""
import json
import math
import shlex
from pathlib import Path
from gcluster.core.common import ROOT

DEFAULT_ORTHOMCL_CUTOFF = "1e-5,0,50,0"


def normalize_orthomcl_cutoff(value=None):
    """Validate and return the legacy four-field OrthoMCL cutoff string.

    Field order follows v1's -Bst/--homologous_gene_cutoff:
    E-value, percent identity, shorter-protein coverage, minimum alignment
    length. The original OrthoMCL module parses the fourth field but does not
    apply it in its graph-building filters; it is retained for compatibility.
    """
    raw = DEFAULT_ORTHOMCL_CUTOFF if value is None or str(value).strip() == "" else str(value).strip()
    fields = [part.strip() for part in raw.split(",")]
    if len(fields) != 4:
        raise ValueError(
            "--orthomcl-cutoff must contain four comma-separated fields: "
            "evalue,identity,coverage,min_alignment_length"
        )
    try:
        evalue, identity, coverage, min_length = map(float, fields)
    except (TypeError, ValueError):
        raise ValueError("--orthomcl-cutoff fields must be numeric") from None
    if not all(math.isfinite(x) for x in (evalue, identity, coverage, min_length)):
        raise ValueError("--orthomcl-cutoff fields must be finite numbers")
    if evalue <= 0:
        raise ValueError("OrthoMCL E-value must be > 0")
    if not 0 <= identity <= 100:
        raise ValueError("OrthoMCL identity must be in [0,100]")
    if not 0 <= coverage <= 100:
        raise ValueError("OrthoMCL coverage must be in [0,100]")
    if min_length < 0:
        raise ValueError("OrthoMCL minimum alignment length cannot be negative")
    # Keep user-supplied notation for a transparent command/log record.
    return raw


def inspect_proteome_inputs(proteomes):
    """Validate one genome/taxon FASTA per input and preserve all gene records."""
    proteomes = Path(proteomes)
    files = sorted(proteomes.glob('*.fasta'))
    if not files:
        raise ValueError('OrthoMCL requires one non-empty FASTA proteome per genome/taxon')
    seen_taxa = set()
    seen_gene_ids = set()
    total = 0
    per_taxon = {}
    for path in files:
        taxon = path.stem
        if taxon in seen_taxa:
            raise ValueError('Duplicate OrthoMCL taxon/proteome name: ' + taxon)
        seen_taxa.add(taxon)
        current = 0
        header = None
        sequence_length = 0
        with path.open(encoding='utf-8') as handle:
            for raw in handle:
                line = raw.strip()
                if not line:
                    continue
                if line.startswith('>'):
                    if header is not None and sequence_length == 0:
                        raise ValueError(f'Empty protein sequence for {header} in {path.name}')
                    header = line[1:].split()[0]
                    if not header:
                        raise ValueError('Empty FASTA identifier in ' + path.name)
                    if header in seen_gene_ids:
                        raise ValueError('Duplicate gene ID across OrthoMCL proteomes: ' + header)
                    seen_gene_ids.add(header)
                    current += 1
                    sequence_length = 0
                else:
                    if header is None:
                        raise ValueError('FASTA sequence encountered before header in ' + path.name)
                    sequence_length += len(line)
            if header is not None and sequence_length == 0:
                raise ValueError(f'Empty protein sequence for {header} in {path.name}')
        if current == 0:
            raise ValueError('Empty OrthoMCL proteome: ' + path.name)
        per_taxon[taxon] = current
        total += current
    return {'proteome_files': len(files), 'taxa': len(files), 'protein_records': total,
            'records_per_taxon': per_taxon,
            'sequence_deduplication': False,
            'identical_sequence_records_retained': True,
            'taxon_unit': 'one input genome per proteome file'}


def run_orthomcl(out, proteomes, runner, args):
    input_audit = inspect_proteome_inputs(proteomes)
    backend = getattr(args, 'orthomcl_search', None) or 'diamond'
    if backend not in ('blastp', 'diamond'):
        raise ValueError('OrthoMCL search backend must be blastp or diamond')
    cutoff = normalize_orthomcl_cutoff(getattr(args, 'orthomcl_cutoff', None))
    cutoff_fields = [float(part.strip()) for part in cutoff.split(',')]
    evalue, identity, coverage, min_length = cutoff_fields
    threads = int(getattr(args, 'threads', None) or 1)
    inflation = float(getattr(args, 'inflation', None) or 1.5)
    if threads < 1:
        raise ValueError('OrthoMCL threads must be positive')
    if inflation <= 1:
        raise ValueError('MCL inflation must be > 1')

    for subdir in ('blast', 'results', 'bin'):
        (out / subdir).mkdir(parents=True, exist_ok=True)
    tools = {'search': 'diamond' if backend == 'diamond' else 'blastp',
             'makedb': 'diamond' if backend == 'diamond' else 'makeblastdb',
             'mcl': 'mcl'}
    wrappers = {}
    for role, key in tools.items():
        runner.used.add(key.upper())
        path = out / 'bin' / role
        path.write_text('#!/bin/sh\nexec ' + shlex.join(runner.argv(key)) + ' "$@"\n')
        path.chmod(0o755)
        wrappers[role] = path
    adapter = ROOT / 'src' / 'gcluster' / 'homology' / 'orthomcl' / 'run.pl'
    runner.run([runner.exe('perl'), adapter, out/'blast', proteomes,
                out/'results', cutoff, threads, wrappers['search'],
                wrappers['makedb'], wrappers['mcl'], inflation, backend], 'orthomcl')

    # Persist the effective settings so users can audit the parameters actually
    # used, independent of unrelated GOI/MMseqs2 options in parameters.json.
    proteome_count = input_audit['proteome_files']
    params = {
        'algorithm': 'database-free OrthoMCL (Gcluster v1.4-derived implementation)',
        'search_backend': backend,
        'cutoff_legacy_order': cutoff,
        'evalue': evalue,
        'identity_percent': identity,
        'coverage_percent_of_shorter_protein': coverage,
        'minimum_alignment_length_legacy_field': min_length,
        'minimum_alignment_length_is_applied_by_original_module': False,
        'blastp_max_target_sequences': 100000 if backend == 'blastp' else None,
        'blastp_legacy_source_flag': '-num_alignments 100000 (not the correct limit option for tabular outfmt 6)',
        'blastp_alpha16_effective_flag': '-max_target_seqs 100000 (BLAST+ tabular-output-compatible target cap)' if backend == 'blastp' else None,
        'diamond_max_target_sequences': 0 if backend == 'diamond' else None,
        'search_threads_per_worker': threads if backend == 'diamond' else threads // max(1, min(proteome_count, threads)),
        'maximum_parallel_search_workers': 1 if backend == 'diamond' else threads,
        'search_strategy': 'single all-vs-all' if backend == 'diamond' else 'bounded per-genome jobs',
        'input_proteome_count': proteome_count,
        'input_protein_records': input_audit['protein_records'],
        'records_per_taxon': input_audit['records_per_taxon'],
        'taxon_unit': 'genome',
        'sequence_deduplication': False,
        'identical_sequence_records_retained': True,
        'gene_id_policy': 'one unique gene ID per record; identical amino-acid sequences are retained',
        'actual_parallel_search_workers': 1 if backend == 'diamond' else min(proteome_count, threads),
        'mcl_inflation': inflation,
        'mcl_threads': threads,
        'generic_evalue_family_identity_family_coverage_reused': False,
        'scope_note': 'The protein input set is controlled separately by --cluster-scope; auto resolves to local for OrthoMCL.'
    }
    (out / 'orthomcl_parameters.json').write_text(
        json.dumps(params, ensure_ascii=False, indent=2) + '\n',
        encoding='utf-8'
    )
