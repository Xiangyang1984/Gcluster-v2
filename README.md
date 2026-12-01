# Gcluster v3

**Gene-centric genomic context analysis, comparison and visualization**

[English](README.md) | [简体中文](README.zh-CN.md)

![Version](https://img.shields.io/badge/version-2.0.0--alpha.20-blue) ![Platform](https://img.shields.io/badge/platform-Linux-lightgrey) ![License](https://img.shields.io/badge/source%20license-GPLv3-green)

Gcluster identifies genes of interest (GOIs) in microbial genomes, extracts their genomic neighborhoods, infers homologous protein families, compares context structures and generates publication-oriented figures. It extends the original Gcluster application ([Bioinformatics, 2020](https://doi.org/10.1093/bioinformatics/btaa212)). This manual describes **v3 alpha.20 (internal version `2.0.0-alpha.20`)**, a development release.

## Contents

- [Overview](#overview)
- [Installation](#installation)
- [Input data](#input-data)
- [Quick start](#quick-start)
- [Genome annotation and GOI detection](#genome-annotation-and-goi-detection)
- [Homologous protein families](#homologous-protein-families)
- [Host phylogeny](#host-phylogeny)
- [Context types and similarity](#context-types-and-similarity)
- [Functional annotation](#functional-annotation)
- [Visualization](#visualization)
- [Reuse and export](#reuse-and-export)
- [Output files](#output-files)
- [Local web interface](#local-web-interface)
- [Troubleshooting](#troubleshooting)
- [Validation and citation](#validation-and-citation)

## Overview

```mermaid
flowchart TD
    A[Genome files and GOI references] --> B[Content detection and CDS preparation]
    B --> C[GOI search and context extraction]
    B --> G[Global protein family inference]
    C --> L[Local protein family inference]
    G --> P[Project global memberships onto contexts]
    C --> P
    L --> R[Flank family mapping and genome prevalence ranking]
    P --> R
    G --> T[Optional shared core gene selection]
    T --> H[Optional host phylogeny]
    R --> S[GCT types and context similarity]
    R --> F[Optional ARG and VF annotation evidence]
    S --> V[Figures and offline HTML report]
    H --> V
    F --> V
```

- Accepts FASTA, GenBank and GFF3 with embedded sequences, including gzip inputs; detects format from content.
- Reuses existing CDS annotations by default and predicts unannotated genomes with Prodigal meta.
- Supports local and global homologous-family inference, including database-free OrthoMCL and OrthoFinder 3.
- Preserves distinct gene IDs even when their protein sequences are identical.
- Ranks flank families by the number of distinct genomes containing them in extracted neighborhoods.
- Supports GCT representatives, boundary-aware structural comparison, optional host phylogeny, ARG/VF screening, flexible legends and SVG/PNG/PDF output.
- Uses ordinary TSV, FASTA, JSONL and Newick files; no SQLite, MySQL or Redis service is required.

## Installation

Run from the unpacked `Gcluster-v3` directory on Linux. Conda and a working Perl/Python runtime are required. The supplied legacy binaries target Linux x86-64; compatible replacements may be needed on other architectures. Use ASCII paths without spaces or shell metacharacters for bundled pubAutoTree workflows.

```bash
bash install.sh --dry-run
bash install.sh --solve-only
bash install.sh
conda activate gcluster2
perl Gcluster.pl --version
perl Gcluster.pl check
perl Gcluster.pl check --homology
```

Expected version: `2.0.0-alpha.20`. The default installer creates/updates the named `gcluster2` environment (not base), with core tools, OrthoFinder, Roary, Panaroo, PanTA, Proteinortho, Prokka, R/tANI packages, Nextflow and BioPerl. A dry run previews the plan; solve-only checks Conda compatibility. Check results on your own machine before analysis.

| Installation command | Purpose |
|---|---|
| `bash install.sh --core` | Essential tools and AMRG_TOOL runtime |
| `bash install.sh --profiles roary orthofinder` | Core plus selected profiles |
| `bash install.sh --profiles amrfinder` | Optional NCBI AMRFinderPlus |
| `bash install.sh --profiles sonicparanoid panacota gtdbtk` | Optional isolated environments |
| `bash install.sh --all --solve-only` | Test all requested profile solutions |
| `bash install.sh --name my_gcluster` | Change main environment name |

All executable paths and resources are centralized in `program_paths.conf`. The installer updates executable paths after successful installation. For manually installed software, use the corresponding executable and mode settings, for example:

```ini
DIAMOND=/path/to/bin/diamond
DIAMOND_MODE=direct
ORTHOFINDER=orthofinder
ORTHOFINDER_MODE=conda
ORTHOFINDER_ENV=gcluster2
```

GTDB-Tk reference data (`GTDBTK_DATA_PATH`), FastOMA resources (`FASTOMA_WORKFLOW`, `FASTOMA_SPECIES_TREE`, `FASTOMA_OMAMER_DB`), external adapters and AMRFinderPlus databases must be configured separately if used. For AMRFinderPlus, initialize the database and set `AMRFINDER_DB`:

```bash
conda run -n gcluster2 amrfinder_update -d /path/to/AMRFinderPlus
perl Gcluster.pl check --functional --arg-tool amrfinder
```

See [installation details](docs/INSTALLATION_ALPHA14.md). Do not assume that every optional engine is installed or usable just because the Gcluster launcher works.

## Input data

| Input | Description |
|---|---|
| `-d`, `--genomes` | Directory containing genome files; normally one file per genome, potentially multiple contigs |
| `-db`, `--query` | GOI reference FASTA; one or more homologous reference sequences |
| `--query-type` | `auto` (default), `protein`, `nt` |
| `--target-map` | Optional TSV mapping reference IDs to target families |
| `--metadata` | Optional TSV with name, taxonomy, habitat and lineage metadata |
| `--accessions`, `--taxon` | Optional configured GenomicDB input selection; requires local resource configuration |
| `-o`, `--out` | Result directory; use a new path for independent runs |
| `-t`, `--threads` | Maximum external-tool threads; default min(CPU count, 16) |

Example protein reference:

```fasta
>aioB_reference
MKKLAVALAA
```

This is a short illustrative FASTA record, not a real reference suitable for a biological search. Use a validated full-length GOI reference in practice. The bundled `tests/aioB.fasta` and `tests/gbk/` can be used for examples. For nucleotide references specify `--query-type nt` when auto-detection is ambiguous. Input file extensions are not used to determine the sequence format. GFF3 must include its sequences in the same file. Do not combine multiple unrelated genomes in a single input file.

## Quick start

### Local analysis with OrthoMCL (DIAMOND)

```bash
perl Gcluster.pl run \
  -d tests/gbk -db tests/aioB.fasta \
  --cluster-tool orthomcl --cluster-scope local \
  --sort similarity --legend-function \
  -t 30 -o result_local
```

### Global OrthoFinder3 analysis and shared pubAutoTree core phylogeny

```bash
perl Gcluster.pl run \
  -d tests/gbk -db tests/aioB.fasta \
  --cluster-tool orthofinder3 --cluster-scope global \
  --orthofinder-mode mcl \
  --tree pubautotree --pubautotree-method core \
  --tree-family-source shared --core-percent 95 \
  --sort phylogeny --legend-function \
  -t 30 -o result_global
```

These examples are alternatives, not successive stages of a single run. The default clustering tool, if omitted, is MMseqs2; the default tree is `none`. Start reading results at `result_local/10_Report/index.html` or the corresponding global report.

## Genome annotation and GOI detection

| Parameter | Default | Meaning |
|---|---|---|
| `--annotation-mode` | `auto` | Reuse input CDS; `prodigal` forces all CDS to be predicted again; `fill-missing` predicts CDS-free contigs only |
| `--prodigal-mode` | `meta` | Prediction mode (`meta` or `single`); does not force prediction |
| `--genetic-code` | `11` | NCBI translation table |
| `--include-rna` | off | Retain annotated RNA features in contexts; RNA is not protein-clustered |
| `--search-tool` | `diamond` | GOI search: `diamond` or `blastp`; `exact` is for testing |
| `--identity` | 40 | GOI identity, percent |
| `--query-coverage` | 80 | Minimum reference coverage, percent |
| `--subject-coverage` | 80 | Minimum candidate coverage, percent |
| `--partial-coverage` | 30 | Partial-hit coverage, percent |
| `--evalue` | 1e-10 | GOI E-value cutoff, independent of family clustering |
| `--hit-mode` | `all` | Select valid GOI copies for context extraction: `all`, `best`, `unique` |
| `--no-rescue` | rescue on | Disable nucleotide rescue |
| `--hmm`, `--hmm-evalue` | unset, 1e-5 | Optional HMM verification |
| `--negative-reference`, `--negative-score-ratio` | unset, 1.0 | Optional competing reference evidence |
| `--erast-advisory` | off | Optional ERAST advisory evidence, not a family engine |

For an annotated genome containing any CDS, `auto` retains the existing annotations for the entire genome, even if some contigs have no CDS. Missing translations are recovered from the annotated coordinates when possible. A genome with no CDS, or a FASTA genome, uses Prodigal. `--annotation-mode prodigal --prodigal-mode meta` forces uniform prediction. The annotation strategy is recorded in `01_Genomes/annotation_provenance.tsv`. Changing it requires `run`.

### Context windows

By default, the program extracts up to 15 genes on each side of the GOI. Use one of the following alternatives with `run`:

```bash
--flank-genes 10
--upstream-genes 5 --downstream-genes 15
--flank-bp 10000
--upstream-bp 5000 --downstream-bp 15000
```

Do not mix explicit gene-count overrides and base-pair windows. Assembly boundaries may cause partial contexts. An unobserved flank is not proof of biological gene absence.

## Homologous protein families

### Choose the analysis scope

| Engine (`--cluster-tool`) | `auto` resolves to | Allowed scope |
|---|---|---|
| `mmseqs2` (default), `linclust` | local | local / global |
| `orthomcl`, `diamond-mcl` | local | local / global |
| `orthofinder3`, `proteinortho` | global | global only |
| `roary`, `panaroo`, `panta` | global | global only |
| `sonicparanoid`, `fastoma`, `panacota` | global | global only |
| `external`, `import` | local | local / global |
| `exact` (testing only) | local | local / global |

`--cluster-scope local` clusters GOI-context proteins (including anchors); `global` clusters all prepared proteins from valid genomes and projects memberships onto the extracted contexts. `auto` chooses the engine's preferred scope. Unsupported combinations fail rather than silently switching scope. PanACoTA and `external` require configured adapters; FastOMA requires its workflow and model resources. Import requires `--family-file` and valid gene/family mappings.

The runtime prints the requested and resolved scope, input size and sequence preservation policy. Inspect `04_Gene_Families/homology_analysis_summary.json` and `family_engine_parameters.json` for actual settings. Distinct gene IDs with identical amino-acid sequences are retained, even within the same genome. Only repeated occurrences of the same gene ID in overlapping contexts are collapsed before clustering. OrthoMCL uses one proteome per input genome/taxon; multiple strains of one named species remain separate taxa. Local and global inference may yield different family memberships.

### Engine parameters

| Parameter | Default / interpretation |
|---|---|
| `--orthomcl-search` | `diamond` (sensitive, multithreaded); `blastp` is optional |
| `--orthomcl-cutoff` | `1e-5,0,50,0`: E-value, identity %, shorter-protein coverage %, legacy alignment-length field (not applied by the original graph algorithm) |
| `--inflation` | 1.5 for applicable MCL workflows |
| `--orthofinder-mode` | `phylogenetic`; use `mcl` for initial orthogroups only (`-og`) |
| `--family-identity`, `--family-coverage` | Unset: preserve installed engine defaults where supported; not OrthoMCL settings |
| `--family-evalue` | Independent DIAMOND+MCL E-value, default 1e-5 |
| `--family-file` | Family membership import file |

Custom DIAMOND+MCL defaults to 50% identity, 70% bilateral coverage and E-value 1e-5. Panaroo uses the required strict cleaning mode and PanTA receives the preparation genetic code. Native software defaults can vary by installed version; adapters control their own settings. In OrthoMCL, DIAMOND and MCL use the requested threads, BLASTP uses bounded concurrent jobs; the Perl graph-building step remains serial. DIAMOND and BLASTP are not guaranteed to produce identical results.

### Family identifiers and flank ranking

HGF IDs reflect the clustering input's distinct-genome count (ties: protein count, then minimum gene ID). For final flank figures, Gcluster separately ranks non-anchor flank families by distinct genomes across **all** extracted contexts, including partial contexts. Multiple copies and multiple regions in the same genome count once; ties use the original family ID. Anchor-only and unassigned features have no flank rank. An anchor family occurring outside the center can be ranked through its non-anchor members. The ranks are shared across local/global workflows, pages, GCT selections, legends and heatmaps; global HGF IDs are not renumbered by replotting.

## Host phylogeny

| `--tree` | Purpose |
|---|---|
| `none` | No host tree (default) |
| `core`, `iqtree2` | Native core-gene IQ-TREE2 workflow |
| `pubautotree` | Bundled pubAutoTree; choose `--pubautotree-method core`, `marker` or `tani` |
| `import` | Existing Newick tree using `--tree-file` |
| `similarity` | Context dendrogram, NOT host phylogeny |
| `marker`, `ani` | Legacy aliases for pubAutoTree marker/tANI |

For core inference, `--tree-family-source auto` reuses compatible global memberships or performs independent global inference. `shared` requires compatible global families; `independent` explicitly recalculates them. `--tree-cluster-tool auto` uses the selected compatible engine, and `--core-percent 95` sets minimum single-copy occupancy across all valid genomes (including GOI-negative genomes). A local family map alone is not suitable for genome-wide core selection.

The integrated pubAutoTree core workflow filters single-copy families, builds a concatenated alignment, and passes it downstream without repeating annotation or family clustering. OrthoFinder `mcl` mode avoids an unnecessary separate OrthoFinder phylogenetic stage. Check `05_Phylogeny/tree_family_provenance.json` for reuse; inspect the actual alignment and tree logs to determine what was inferred.

| Additional parameter | Options / default |
|---|---|
| `--tree-sequence` | `protein` (profile default) / `nucleotide` |
| `--tree-sites` | `all` (profile default) / `snp` (nucleotide) |
| `--tree-recombination` | `none` / `clonalframeml` (nucleotide) |
| `--tree-alignment` | `muscle` / `mafft` / `codon` (nucleotide) |
| `--tree-model` | Custom model or `auto` |
| `--tree-model-selection` | `custom`, `modelfinder`, `modeltest-ng`, `jmodeltest`, `prottest`, `jmodeltest-prottest` (choose a compatible model/alphabet) |
| `--tree-display` | `original` / `filtered` |
| `--tree-taxonomy`, `--tree-marker-infer` | `yes` / `no` |
| `--native-tree-sequence` | `protein` / `nucleotide` |
| `--native-tree-alignment` | `mafft` (default) / `muscle` / `codon` |
| `--native-tree-model` | `MFP` by default |
| `--native-tree-bootstrap` | 0 or >=1000; default 0 |

The marker method requires GTDB-Tk reference data. tANI is an ANI-based distance workflow, not a core-gene ML phylogeny. These methods do not reuse the core-family map in the same way. See [tree integration](docs/ALPHA8.md) and [tree options](docs/ALPHA9.md).

## Context types and similarity

GCT denotes a genomic context type. By default, one representative per GCT is used in similarity analysis, including partial contexts. Structure metrics compare observed flank sides and handle partial boundaries; sequence-based metrics have separate definitions.

| `--similarity-method` | Definition |
|---|---|
| `dice`, `1`–`6` | Homologous-family composition (legacy formulas) |
| `7`–`9` | Family order, orientation or adjacency metrics |
| `structure`, `10` (default) | Composite of Dice, oriented LCS and adjacency |
| `nucleotide` | Global DNA edit similarity, not BLAST identity or ANI |
| `protein` | Maximum-weight one-to-one protein sequence matching within shared families |
| `hybrid` | Mean of structural and nucleotide similarity |

```bash
perl Gcluster.pl similarity -o result_local \
  --similarity-scope representatives \
  --similarity-method structure --similarity-order mean \
  --similarity-output full --sort similarity
```

| Parameter | Default / behavior |
|---|---|
| `--similarity-scope` | `representatives`; `complete-regions` is legacy complete-only mode |
| `--similarity-order` | `mean` (high to low) or `cluster` (average-linkage leaf order) |
| `--similarity-statistics` | `composition,structure`; use `all`, `selected` or comma-separated metrics |
| `--similarity-output` | `auto`; `full` requires exact matrix, `summary` skips matrix |
| `--max-similarity-types` | 1500 |
| `--max-matrix-regions` | 2000 |
| `--similarity-samples` | 100000 |
| `--max-sequence-types` | 200 |
| `--sequence-samples` | 2000 |
| `--seed` | 42 |

For example, 186 GCT representatives imply 17,205 unordered pairs if exact comparison is permitted. Large jobs may be sampled or require increased caps; sequence comparisons can be expensive. Inspect `06_Similarity/region_similarity_summary.tsv`, `region_similarity_representatives.tsv`, `region_similarity_per_type.tsv`, `region_similarity_order.tsv`, and optional `matrix_*.tsv` / `context_tree_*.nwk`. Do not interpret the context dendrogram as a host evolutionary tree. See [similarity formulas](docs/ALPHA6.md) and [GCT workflow](docs/ALPHA15.md); alpha.15 supersedes the older complete-only policy.

## Functional annotation

```bash
perl Gcluster.pl run -d tests/gbk -db tests/aioB.fasta \
  --functional-annotation all --arg-tool amrg \
  --functional-scope local --functional-extract-fasta \
  --legend-function -t 30 -o result_function
```

`--functional-annotation none|arg|vf|all` defaults to `none`. ARG uses bundled AMRG_TOOL by default, or optional AMRFinderPlus (`--arg-tool amrfinder`); VF uses AMRG_TOOL. `--functional-scope local|global` selects context CDS or all prepared CDS independently of the family-clustering scope. `--amrg-arg-cutoff` (config default `1e-5,90,90,30`) and `--amrg-vf-cutoff` (`1e-5,70,90,30`) are ordered as E-value, identity, coverage, minimum alignment length. No metal-resistance-gene (MRG) analysis is implemented. Functional evidence is reference-based, not experimental validation. Annotation reuse avoids repeated gene prediction. For new ARG/VF evidence use a new run; replotting alone cannot create it. See [functional backends](docs/FUNCTIONAL_BACKENDS.md).

## Visualization

### Region display and sorting

```bash
perl Gcluster.pl plot -o result_local --display-mode all --page-size 100
perl Gcluster.pl plot -o result_local --display-mode representatives \
  --gct-limit 0 --sort similarity --page-size 25
perl Gcluster.pl plot -o result_local --display-mode top --display-top 30 --sort frequency
```

| Parameter | Values / interpretation |
|---|---|
| `--display-mode` | `auto` (default), `all`, `representatives`, `top` |
| `--display-top` | 20 by default; applies to `top` |
| `--gct-limit` | 50 by default; 0 shows all GCTs in independent overview |
| `--sort` | `auto`, `genome`, `phylogeny`, `similarity`, `frequency`, `reference`, `custom` |
| `--reference-region`, `--custom-order` | Reference region ID or a file of region IDs, one per line |
| `--collapse` | `auto`, `none`, `composition`, `structure`, `sequence`, `approximate` |
| `--collapse-threshold` | 0.95 for approximate grouping |
| `--page-size` | 100 rows per page |
| `--similarity-tree-display` | `representatives` (default) or `all` |

`auto` sorting prefers the host tree when available, otherwise genome order (context-tree mode uses similarity). `--sort phylogeny` cannot be combined with `--display-mode representatives` or `top`. Changing display grouping does not redefine families or GCT frequencies.

### Colors and functional legends

```bash
perl Gcluster.pl plot -o result_local \
  --color-mode distinct --color-strategy frequency \
  --color-selection top --max-colored-families 30 \
  --color-frequency-unit genome --legend all --legend-function \
  --figure-formats svg,png,pdf
```

| Parameter | Values / default |
|---|---|
| `--color-mode` | `distinct` (default), `palette`, `auto`, `custom`, `none`, `colorblind` |
| `--color-strategy` | `frequency` (default), `adjacency` |
| `--color-selection` | `auto` (default), `all`, `threshold`, `top`, `custom`, `none` |
| `--max-colored-families` | 30 configured; 0 unlimited except auto policy |
| `--min-color-gene-count` | 2 by default |
| `--min-color-region-count`, `--min-color-genome-count` | 0 by default |
| `--min-color-region-percent`, `--min-color-genome-percent`, `--min-family-color-frequency` | 0 by default |
| `--color-frequency-unit` | `genome` (default), `region`, `all-genomes` |
| `--genome-frequency-denominator` | `represented` (default), `all` |
| `--color-singletons` | off; enable to color one-gene flank families |
| `--highlight-genes`, `--highlight-families` | Comma-separated exact matching labels/IDs |
| `--family-colors`, `--palette`, `--color-config` | Custom TSV, RGB palette or style configuration |
| `--legend` | `all` (embedded + separate), `separate`, `none` |
| `--legend-label` | `counts` (default), `family`, `gene`, `product` |
| `--legend-function` / `--no-legend-function` | Show / hide family functions; off by default |
| `--figure-formats` | `svg` (default); comma-separated `svg,png,pdf` with optional CairoSVG |

The default distinct palette prioritizes perceptual separation. GOI anchors remain red by default; neutral fills identify uncolored/singleton or unassigned features. The ordinary automatic color cap may be adjusted; threshold filters combine with AND and explicit colors/highlights have priority. Many distinct colors are not necessarily visually distinguishable. The style file is `config/figures/figure_colors.conf`.

With `--legend-function`, specific ARG/VF reference labels take priority; otherwise an informative consensus CDS product is selected, with gene/generic annotation fallback. Uncolored families are individually listed rather than collapsed, which can make the legend long. These are descriptive consensus labels, not verified biochemical functions. `family_functions.tsv` records the evidence and support. Legend ordering remains the flank-genome rank. To hide functions again, use `plot --no-legend-function`.

## Reuse and export

| Command | Recomputes |
|---|---|
| `run` | Full workflow |
| `recluster` | Families and dependent context types, similarity, statistics and figures from saved prepared genomes/contexts |
| `similarity` | Similarity and dependent visualization |
| `plot` | Visualization only; uses stored similarity results |
| `export` | Selected existing sequences |
| `check` | Dependency availability |
| `serve` | Local HTTP service |

Keep the entire project, particularly `00_Project/tables/` and `parameters.json`. Back up before in-place updates. A figures-only archive is insufficient. Use a new `run` for changed annotation, GOI or context windows.

```bash
perl Gcluster.pl recluster -o result_local \
  --cluster-tool mmseqs2 --cluster-scope local \
  --family-native-defaults -t 30

perl Gcluster.pl similarity -o result_local \
  --similarity-method protein --sort similarity

perl Gcluster.pl plot -o result_local --legend-function
```

Reclustering does not automatically rebuild a shared core tree after changed global memberships. Inspect `00_Project/recluster_tree_status.json` if present; a stale tree must be rebuilt via a new run. Do not use an outdated phylogeny for the new family map. Replotting does not change HGF IDs. `--family-native-defaults` resets saved family options before explicit overrides.

Example sequence exports (replace IDs with actual project IDs):

```bash
perl Gcluster.pl export -o result_local --gene GENE_ID --type faa --output gene.faa
perl Gcluster.pl export -o result_local --family HGF0000001 --type fna --output family.fna
perl Gcluster.pl export -o result_local --region R00000001 --type region --output context.fna
perl Gcluster.pl export -o result_local --gct GCT_ID --type region --output gct.fna
perl Gcluster.pl export -o result_local --genome G0000001 --type genome --output genome.fna
```

## Output files

| Directory | Contents |
|---|---|
| `00_Project/` | Parameters, logs, internal tables, project provenance |
| `01_Genomes/` | Prepared sequences, annotation provenance, genome/feature manifests |
| `02_Interested_Gene/` | GOI calls, copies, distribution and FASTA |
| `03_Genomic_Context/` | Region coordinates, genes, flank sequences |
| `04_Gene_Families/` | Family membership, native engine results, scope and prevalence tables |
| `05_Phylogeny/` | Optional host tree, leaf mapping, core selection and provenance |
| `06_Similarity/` | Similarity summaries, order, dendrogram and optional matrix |
| `07_Context_Types/` | GCT memberships, signatures and abundances |
| `08_Statistics/` | Family positions, co-occurrence, diversity and stratification |
| `09_Figures/` | Figures, legends, flank ranking, colors and family functions |
| `10_Report/` | Offline HTML report (`index.html`) |
| `11_Functional_Annotation/` | Optional ARG/VF evidence |

`RESULTS.md` and `RESULTS.tsv` identify available result stages. Key checks: `04_Gene_Families/flank_family_genome_prevalence.tsv` (rank, genome counts and denominators), `flank_family_members.tsv` (non-anchor member records), `09_Figures/gene_family_colors.tsv` (rank, colors and functions), `family_functions.tsv` (functional evidence), and `05_Phylogeny/tree_family_provenance.json` (shared core family source, when applicable). Optional files depend on the chosen workflow.

## Local web interface

```bash
perl Gcluster.pl serve --jobs jobs --host 127.0.0.1 --port 8080 --threads 16
```

Open `http://127.0.0.1:8080` locally. The web form exposes supported engine, scope and legend-function settings. Default maximum upload is 512 MiB and default queued/running job cap is 8 (`--max-upload-mb`, `--max-queued-jobs`). Use only for trusted users; public deployment requires separate security review, authentication and resource controls.

## Troubleshooting

| Problem | Suggested action |
|---|---|
| Dependency missing | Activate the correct environment, check `program_paths.conf`, run `check --homology` |
| Prodigal short-contig error | Use default `meta` and `auto`; check annotation provenance; rerun preparation if needed |
| Unexpected global/local scope | Inspect the runtime scope summary; specify `--cluster-scope` explicitly |
| Shared core tree rejected | Use a global-capable engine with `--cluster-scope global`, or allow `auto`/`independent` |
| Missing or partial contexts | Inspect GOI calls and contig boundaries; do not treat missing sequence as absence |
| Only some GCTs shown | Set `--display-mode representatives --gct-limit 0`; adjust page size and similarity limits |
| Similarity parameter rejected by plot | Use the `similarity` command |
| PNG/PDF missing | Check CairoSVG and conversion logs; SVG remains the native format |
| Legend too long | Use `--no-legend-function` or `--legend separate`; restrict ordinary colors as needed |
| Existing project lacks internal tables | Restore the complete project or run again |

For all supported flags, use `perl Gcluster.pl run --help`, `perl Gcluster.pl plot --help`, `perl Gcluster.pl recluster --help`, and the corresponding subcommand help.

## Validation and citation

Alpha.20 includes automated tests for scope resolution, gene-ID retention, taxon-separated OrthoMCL input and family function legends. See [alpha.20 notes](docs/ALPHA20.md). Unit/synthetic tests use mocked external tools in some cases; full real-tool comparisons, Conda solves across systems, public deployment security and very large datasets are not universally validated. This is not a stable release. Report the exact release, tool versions, scope, cutoff settings, annotation strategy, reference sequences and tree options when publishing results.

Cite the original Gcluster publication: *Bioinformatics* **36**, 3871–3873 (2020), [doi:10.1093/bioinformatics/btaa212](https://doi.org/10.1093/bioinformatics/btaa212). Cite the external engines and databases actually used. Source code is distributed under GPLv3; see [COPYING](COPYING). Bundled third-party binaries, reference data and databases retain their own licenses/terms; verify redistribution rights before publishing a public repository.
