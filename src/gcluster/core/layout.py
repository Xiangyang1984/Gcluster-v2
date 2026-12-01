"""Canonical result directory owners and lightweight user-facing result index."""
from pathlib import Path
from gcluster.core.common import tsv

STAGES = (
    ('00_Project', 'Parameters, logs, internal JSONL working files'),
    ('01_Genomes', 'Genome and feature manifests; prepared FASTA'),
    ('02_Interested_Gene', 'Target gene calls, copy numbers, prevalence and FASTA'),
    ('03_Genomic_Context', 'Region coordinates, features and sequence FASTA'),
    ('04_Gene_Families', 'Family assignment, genome prevalence rank, effective engine parameters and native clustering results'),
    ('05_Phylogeny', 'Optional host phylogeny and leaf mapping'),
    ('06_Similarity', 'Context similarity distribution, order, dendrograms and optional matrix'),
    ('07_Context_Types', 'GCT membership, types, signatures and frequencies'),
    ('08_Statistics', 'Family positions, co-occurrence, diversity and stratification'),
    ('09_Figures', 'SVG/PNG/PDF, effective color mapping and display groups'),
    ('10_Report', 'Offline HTML result browser'),
    ('11_Functional_Annotation', 'Optional ARG/VF reference evidence and context statistics'),
)


def stage_dirs(root):
    return {i: Path(root) / name for i, (name, _) in enumerate(STAGES)}


def write_index(root):
    root=Path(root)
    tsv(root/'RESULTS.tsv',['directory','status','contents'],
        ((name,'available' if (root/name).is_dir() else 'not generated',description)
         for name,description in STAGES))
    lines=['# Gcluster result guide','','Start with `10_Report/index.html`. The table below lists the owning directory for each result.', '', '| Directory | Status | Contents |','|---|---|---|']
    for name,desc in STAGES:
        lines.append(f'| {name} | {"available" if (root/name).is_dir() else "not generated"} | {desc} |')
    lines.extend(['','Internal JSONL tables and logs are in `00_Project`. They are ordinary files, not SQLite. Keep them for replot/export.',''])
    (root/'RESULTS.md').write_text('\n'.join(lines),encoding='utf-8')
