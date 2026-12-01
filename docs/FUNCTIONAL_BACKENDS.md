# Functional analysis backends in Gcluster v2.0-alpha.14

## Scope: ARG and VF only

Gcluster exposes exactly two functional categories:

- **ARG**: antibiotic resistance genes.
- **VF**: virulence factors.

There is no metal-resistance-gene analysis feature in Gcluster. The bundled historical AMRG_TOOL source internally calls the supplied VFDB branch `MRG`; this is a legacy name only. Its `MRG` branch is mapped to the VFDB nucleotide database (`vfdb_fnn_full_workplace-20260102`), and Gcluster exposes its results as VF. No ComMet or other metal-resistance database is configured or searched.

## ARG backend selection

`--arg-tool amrg` (default) uses the original bundled AMRG_TOOL ARG database and its original BLASTN-based workflow.

`--arg-tool amrfinder` uses NCBI AMRFinderPlus as an optional alternative ARG caller. It is run in the standard AMR mode, not with `--plus`. It does not replace VF analysis.

`--arg-tool none` disables ARG calling. If ARG is requested in `--functional-annotation`, this is invalid; use `--functional-annotation vf` for VF only.

## VF analysis

VF is always analyzed by the original AMRG_TOOL against the supplied VFDB nucleotide reference set. AMRFinderPlus is never used as the VF backend.

## Avoiding duplicate annotation: AMRG_TOOL `-Ss T`

Gcluster performs genome preparation and gene prediction/annotation once. Its prepared records already contain contig sequences, CDS nucleotide sequences, coordinates, strand, gene names and product annotations.

The AMRG_TOOL adapter writes these existing records into the legacy input structure expected by AMRG_TOOL:

- `Whole_gene/<genome_id>.fasta`: exact stored CDS nucleotide sequences. FASTA headers retain the Gcluster gene ID and a per-genome source filename so AMRG_TOOL can map hits back to Gcluster genes.
- `Whole_TFT/<genome_id>.tbl`: contig headers and tab-delimited CDS feature rows, with coordinates converted from Gcluster's 0-based half-open form to 1-based inclusive coordinates.

It then calls the original AMRG_TOOL with `-Ss T`. This skips AMRG_TOOL STEP-1 (sequence extraction and Prodigal/Prokka annotation) and starts its original BLASTN search, mapping and statistics stages using the prepared `Whole_gene` and `Whole_TFT` files. The exact stored CDS sequence is used, including split/compound CDSs; a second annotation pass is not performed.

For `--functional-scope local`, only CDSs present in the extracted Gcluster contexts are staged. For `global`, all prepared CDSs are staged. The ARG and VF analyses use separate workspaces and their respective configured reference databases and cutoffs.

The bundled AMRG_TOOL entry point and the Gcluster adapter normalize legacy VFDB artifacts from `MRG_*` to `VF_*`, and Gcluster writes normalized `ARG_hits.tsv`, `VF_hits.tsv` and `genome_ARG_VF_summary.tsv` files. The original AMRG_TOOL source is preserved under `third_party/AMRG_TOOL/`.

Use `--functional-extract-fasta` to pass `-Ef T` to AMRG_TOOL and extract nucleotide FASTA sequences for filtered ARG/VF hits.

## Configuration

Set the following paths and cutoffs in `program_paths.conf`:

```ini
AMRG_TOOL_HOME=${GCLUSTER_HOME}/third_party/AMRG_TOOL
AMRG_TOOL_SCRIPT=${GCLUSTER_HOME}/third_party/AMRG_TOOL/AMRG_TOOL.pl
AMRG_ARG_DB=${GCLUSTER_HOME}/third_party/AMRG_TOOL/database/NCBI-AMR-nr-20251203_workplace
AMRG_VF_DB=${GCLUSTER_HOME}/third_party/AMRG_TOOL/database/vfdb_fnn_full_workplace-20260102
AMRG_ARG_CUTOFF=1e-5,90,90,30
AMRG_VF_CUTOFF=1e-5,70,90,30
```

The AMRG_TOOL adapter resolves `PERL`, `BLASTN` and `MAKEBLASTDB` from the same `program_paths.conf`. The wrapper passes the resolved BLASTN and makeblastdb paths to the Perl program explicitly, so it does not depend on the interactive shell's PATH. In the Gcluster `-Ss T` workflow, per-genome BLAST outputs are concatenated with Perl file I/O and BLAST commands use argument-list execution; installation, database and result paths may therefore contain spaces. Optional legacy Prodigal/Prokka/heatmap routines are not invoked by this adapter.

## AMRFinderPlus database

AMRFinderPlus is not installed by the default setup. Install its optional profile into the same `gcluster2` environment:

```bash
bash install.sh --profiles amrfinder --solve-only
bash install.sh --profiles amrfinder
conda run -n gcluster2 amrfinder_update -d /path/to/AMRFinderPlus
```

Set `AMRFINDER_DB=/path/to/AMRFinderPlus` in `program_paths.conf`. The actual database directory must be populated and compatible with the installed AMRFinderPlus version. Results are written under `11_Functional_Annotation/AMRFinderPlus/`.

## pubAutoTree tANI R dependencies

The tANI dependency checker requires `Rscript` and the R packages:
`ape`, `phangorn`, `MASS`, `Matrix`, `reshape2`, `OpenMx`, `stringr`.
The default standard installation includes R 4.4.0 and these packages in `gcluster2`. Verify the configured executable with:

```bash
perl Gcluster.pl check --tree pubautotree --pubautotree-method tani
```

Passing dependency checks is not a substitute for a real tANI end-to-end run on the target server.
