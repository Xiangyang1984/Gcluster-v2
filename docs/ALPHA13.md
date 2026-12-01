> Superseded by alpha.14: AMRG_TOOL now consumes Gcluster-prepared `Whole_gene`/`Whole_TFT` inputs and is invoked with `-Ss T`, avoiding repeated sequence processing and annotation. AMRFinderPlus is optional and not part of the default install.

# Gcluster v2.0-alpha.13

## Main changes

1. Functional analysis is restricted to ARG and VF. There is no MRG analysis feature.
2. The original bundled AMRG_TOOL is the default ARG backend and the only VF backend.
3. NCBI AMRFinderPlus is an optional alternative ARG backend only; it does not replace VF analysis and is not run with `--plus`.
4. AMRG_TOOL's legacy internal `MRG` branch is mapped only to the supplied VFDB directory and its output artifacts are normalized to `VF`.
5. The adapter reconstructs temporary GenBank records from Gcluster-prepared contigs/CDS (preserving genomic coordinates where possible, with exact-sequence fallback for split features), invokes the original AMRG_TOOL separately for ARG and VF, and normalizes its mapping files into Gcluster TSV outputs.
6. The retired Gcluster-native reference BLAST module is removed so it cannot be mistaken for a third ARG/VF caller.
7. `gcluster2` default installation includes the compatible main-environment profiles: core tools, R 4.4.0 plus the seven pubAutoTree tANI R packages, Nextflow, AMRFinderPlus and BioPerl required by AMRG_TOOL. The installer performs a dry-run solve before mutation and refuses protected core downgrades/removals.
8. SonicParanoid, PanACoTA and GTDB-Tk remain separate optional environments due to their distinct dependency stacks. FastOMA is a Nextflow workflow using the main Nextflow runtime and separately configured workflow/species-tree/OMAmer resources; it does not need a standalone `fastoma` Conda executable profile.
9. All programs and database paths remain centralized in `program_paths.conf`.

## Install

```bash
# Preview default installation
bash install.sh --dry-run

# Solve all default main-environment dependencies without installing
bash install.sh --solve-only

# Install compatible standard profiles into one gcluster2 environment
bash install.sh

# Optional isolated environments (each profile is solved separately)
bash install.sh --profiles sonicparanoid panacota gtdbtk --solve-only
bash install.sh --profiles sonicparanoid panacota gtdbtk
```

If Conda proposes downgrading/removing protected packages in the main environment, the installer refuses the transaction. Do not bypass that guard; install the conflicting profile in its isolated environment.

## Check

```bash
conda activate gcluster2
perl Gcluster.pl check
perl Gcluster.pl check --functional --arg-tool amrg
perl Gcluster.pl check --functional --arg-tool amrfinder
perl Gcluster.pl check --tree pubautotree --pubautotree-method tani
perl Gcluster.pl check --tree pubautotree --pubautotree-method marker
perl Gcluster.pl check --tree pubautotree --pubautotree-method core
```

`--functional --arg-tool amrfinder` checks AMRFinderPlus for ARG and the bundled AMRG_TOOL/VFDB path for VF.

## Functional examples

```bash
# AMRG_TOOL ARG + VF
perl Gcluster.pl -d genomes -db goi.faa -o result \
  --functional-annotation all --arg-tool amrg

# AMRFinderPlus ARG alternative + AMRG_TOOL VF
perl Gcluster.pl -d genomes -db goi.faa -o result_amrfinder \
  --functional-annotation all --arg-tool amrfinder

# VF only
perl Gcluster.pl -d genomes -db goi.faa -o result_vf \
  --functional-annotation vf
```

## Validation boundary

Static Python compilation, Perl main-entry syntax, CLI help parsing and unit tests are included in this package build. Actual Conda solves, BioPerl availability, AMRG_TOOL BLASTN runs, AMRFinderPlus database initialization, and pubAutoTree core/marker/tANI end-to-end runs must be verified on the target server. No result is claimed as end-to-end validated without those server-side runs.
