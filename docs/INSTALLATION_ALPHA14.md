# Installation strategy (alpha.14)

## Default unified environment

The default `bash install.sh` installs the standard compatible main profiles into one named `gcluster2` environment:

- core Gcluster tools, BLAST+, DIAMOND, MMseqs2, Prodigal, MCL, HMMER, MAFFT and IQ-TREE2;
- OrthoFinder, Roary, Panaroo, Panta, Proteinortho and Prokka;
- R 4.4.0 plus `ape`, `phangorn`, `MASS`, `Matrix`, `reshape2`, `OpenMx` and `stringr` for pubAutoTree tANI;
- Nextflow;
- BioPerl (`perl-bioperl`) required by the original AMRG_TOOL.

AMRFinderPlus is optional and is not installed by default. It can be installed into the same `gcluster2` environment:

```bash
bash install.sh --profiles amrfinder --solve-only
bash install.sh --profiles amrfinder
```

The installer tests the requested Conda transaction before mutation and refuses package removals or protected core-package downgrades/changes. Run `bash install.sh --solve-only` before installation, especially when updating an existing environment.

## Isolated environments

SonicParanoid, PanACoTA and GTDB-Tk remain in separate environments because their Python/Prokka dependency stacks can conflict with the main environment:

```bash
bash install.sh --profiles sonicparanoid panacota gtdbtk --solve-only
bash install.sh --profiles sonicparanoid panacota gtdbtk
```

The installer still writes all executable paths to the single `program_paths.conf`.

## Databases and external resources

AMRG_TOOL ARG and VF databases are bundled under `third_party/AMRG_TOOL/database/`. AMRFinderPlus database files are not bundled:

```bash
conda run -n gcluster2 amrfinder_update -d /path/to/AMRFinderPlus
```

Set `AMRFINDER_DB` in `program_paths.conf`. GTDB-Tk reference data are also external and must be configured with `GTDBTK_DATA_PATH`. FastOMA workflow, species tree and OMAmer database paths are external and are set with `FASTOMA_WORKFLOW`, `FASTOMA_SPECIES_TREE` and `FASTOMA_OMAMER_DB`.

## Checks

```bash
perl Gcluster.pl check
perl Gcluster.pl check --functional --arg-tool amrg
perl Gcluster.pl check --functional --arg-tool amrfinder
perl Gcluster.pl check --tree pubautotree --pubautotree-method tani
perl Gcluster.pl check --tree pubautotree --pubautotree-method marker
```
