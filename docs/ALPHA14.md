# Gcluster v2.0-alpha.14

## Functional-analysis corrections

1. Gcluster functional analysis is limited to ARG and VF. No MRG analysis is provided.
2. The original bundled AMRG_TOOL is the default ARG backend and the only VF backend.
3. The original AMRG_TOOL's internal `MRG` selector is the historical name of its supplied VFDB branch. The public Gcluster interface and outputs use `VF`.
4. NCBI AMRFinderPlus is an optional alternative ARG caller only. It does not run with `--plus`, does not identify VF, and is not installed by the default setup.
5. Gcluster prepares genomes and CDSs once. The adapter stages the prepared CDS FASTA and TFT feature tables into AMRG_TOOL's `Whole_gene/` and `Whole_TFT/` directories, then explicitly runs AMRG_TOOL with `-Ss T`. This avoids repeating sequence processing or Prodigal/Prokka annotation.
6. AMRG_TOOL receives the exact stored CDS nucleotide sequences. Gcluster gene IDs are retained in query headers and normalized hit tables.
7. ARG and VF use separate AMRG_TOOL workspaces, databases and cutoffs. Legacy VF `MRG_*` result filenames are normalized to `VF_*`.
8. `--functional-extract-fasta` exposes AMRG_TOOL's `-Ef T` output option.
9. `BLASTN` and `MAKEBLASTDB` are resolved through `program_paths.conf` and passed to the AMRG_TOOL process explicitly.
10. The default Conda setup includes BioPerl, the AMRG_TOOL runtime dependency, and R 4.4.0 with the seven pubAutoTree tANI R packages. AMRFinderPlus is an optional install profile.

## Install

```bash
bash install.sh --dry-run
bash install.sh --solve-only
bash install.sh
conda activate gcluster2
perl Gcluster.pl check
perl Gcluster.pl check --functional --arg-tool amrg
perl Gcluster.pl check --tree pubautotree --pubautotree-method tani
```

Optional AMRFinderPlus:

```bash
bash install.sh --profiles amrfinder --solve-only
bash install.sh --profiles amrfinder
conda run -n gcluster2 amrfinder_update -d /path/to/AMRFinderPlus
```

The optional isolated dependency stacks remain SonicParanoid, PanACoTA and GTDB-Tk. All program paths remain in `program_paths.conf`. The Gcluster AMRG_TOOL `-Ss T` path uses argument-list process calls and Perl file I/O for BLAST result aggregation, so AMRG_TOOL, database and result paths may contain spaces. The separate legacy pubAutoTree helpers retain their own ASCII-path restrictions.

## Functional examples

```bash
# Original AMRG_TOOL for ARG + VF; Gcluster annotations are reused with -Ss T
perl Gcluster.pl -d genomes -db goi.faa -o result \
  --functional-annotation all --arg-tool amrg --functional-scope global

# AMRFinderPlus for ARG; original AMRG_TOOL still runs VF
perl Gcluster.pl -d genomes -db goi.faa -o result_amrfinder \
  --functional-annotation all --arg-tool amrfinder

# VF only with the original AMRG_TOOL
perl Gcluster.pl -d genomes -db goi.faa -o result_vf \
  --functional-annotation vf --functional-extract-fasta
```

## Validation boundary

The build validation includes Python compilation, CLI parsing, unit tests for prepared CDS/TFT staging, an assertion that the AMRG_TOOL invocation always contains `-Ss T`, Perl syntax checks and a synthetic AMRG_TOOL workflow using stub BLASTN/makeblastdb executables. Actual Conda solving, real BioPerl checks, real BLASTN searches on a target dataset, AMRFinderPlus database initialization and pubAutoTree core/marker/tANI end-to-end runs must still be checked on the target server. No real-data biological results are claimed by the package build.
