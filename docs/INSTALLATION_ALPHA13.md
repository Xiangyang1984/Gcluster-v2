# Installation strategy (alpha.13)

## One main environment

The default `bash install.sh` standard profiles install into the single `gcluster2` environment:
- core Gcluster tools;
- OrthoFinder, Roary, Panaroo, Panta, Proteinortho and Prokka;
- MAFFT, IQ-TREE2, RAxML-NG, FastTree, skani and SNP-sites;
- R 4.4.0 plus ape, phangorn, MASS, Matrix, reshape2, OpenMx and stringr;
- Nextflow;
- NCBI AMRFinderPlus;
- BioPerl (`perl-bioperl`) required by the original AMRG_TOOL.

The installer first solves the requested environment transaction and refuses package removals or changes/downgrades to protected core packages. Use `bash install.sh --solve-only` before the actual install.

To install only the essential main-environment tools (including BioPerl required by AMRG_TOOL), use `bash install.sh --core`. To explicitly solve/install the optional-but-compatible main profiles in one transaction, use `bash install.sh --profiles r nextflow amrfinder amrg_tool --solve-only` followed by the same command without `--solve-only`.

## Isolated environments for distinct dependency stacks

```bash
bash install.sh --profiles sonicparanoid panacota gtdbtk --solve-only
bash install.sh --profiles sonicparanoid panacota gtdbtk
```

These profiles create `gcluster2-sonicparanoid`, `gcluster2-panacota`, `gcluster2-gtdbtk`. The installer still writes all executable paths into the one `program_paths.conf`.

## Reference databases

AMRG_TOOL ARG and VF reference files are bundled under `third_party/AMRG_TOOL/database/`.

AMRFinderPlus database is not bundled; initialize it after installing AMRFinderPlus:

```bash
mkdir -p /path/to/AMRFinderPlus
conda run -n gcluster2 amrfinder_update -d /path/to/AMRFinderPlus
```

Set `AMRFINDER_DB=/path/to/AMRFinderPlus` (or the actual initialized database subdirectory required by the installed AMRFinderPlus version) in `program_paths.conf`.

GTDB-Tk reference data is not bundled. Install a database release compatible with the installed GTDB-Tk version and set `GTDBTK_DATA_PATH`.

## Checks

```bash
perl Gcluster.pl check
perl Gcluster.pl check --functional --arg-tool amrg
perl Gcluster.pl check --functional --arg-tool amrfinder
perl Gcluster.pl check --tree pubautotree --pubautotree-method tani
```


## FastOMA workflow

FastOMA is called through the main `NEXTFLOW` executable in `gcluster2`; it is not installed as a separate `fastoma` Conda command. Configure `FASTOMA_WORKFLOW`, `FASTOMA_SPECIES_TREE`, and `FASTOMA_OMAMER_DB` in `program_paths.conf`. The workflow and OMAmer model are external resources and must match the selected FastOMA release.

## PanACoTA integration boundary

The PanACoTA executable can be installed in `gcluster2-panacota`, but the current Gcluster homology registry expects a normalized `PANACOTA_ADAPTER` script. Installing the upstream executable alone does not complete the Gcluster adapter contract. Do not select the PanACoTA engine until that adapter is configured and tested.
