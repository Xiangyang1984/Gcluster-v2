# Gcluster v3 alpha.20 — unified homology scope, taxon-preserving inputs and functional legends

## Unified `--cluster-scope`

`--cluster-scope` is the single scope selector for `run` and `recluster`:

- `auto` (default): resolve to the preferred supported scope in the homology-engine registry. Engines supporting both scopes default to `local`; engines requiring whole-genome input resolve to `global`.
- `local`: cluster the protein-coding genes in extracted GOI contexts (GOI anchors plus flanking CDS). A gene ID that appears in overlapping contexts is included once; distinct gene IDs remain separate even if their protein sequences are identical.
- `global`: cluster all prepared protein-coding genes from valid input genomes, then project the resulting family memberships onto the extracted contexts.

At runtime Gcluster prints the engine, requested scope, resolved scope, input protein set, number of protein records, number of genome/taxon proteomes, deduplication policy and flank-family ranking rule. The same details are written to `04_Gene_Families/homology_analysis_summary.json` and `family_engine_parameters.json`. The web form exposes the same scope selector and explains the three choices.

Examples:

```bash
# Engine-preferred scope (MMseqs2 and OrthoMCL resolve to local)
perl Gcluster.pl run -d genomes -db goi.faa --cluster-tool orthomcl --cluster-scope auto -t 30 -o local_result

# Explicit whole-genome OrthoMCL clustering, followed by projection to contexts
perl Gcluster.pl run -d genomes -db goi.faa --cluster-tool orthomcl --cluster-scope global -t 30 -o global_result

# OrthoFinder3 requires global scope
perl Gcluster.pl run -d genomes -db goi.faa --cluster-tool orthofinder3 --cluster-scope auto -t 30 -o orthofinder_result
```

## Sequence identity preservation in local mode

Gcluster does not perform sequence-level dereplication before homology clustering. In local mode, the same gene ID repeated in overlapping context windows is collapsed to one input record, but distinct gene IDs are retained, including exact amino-acid sequence matches within one genome or between genomes. This preserves gene-copy and genome/taxon membership information.

For OrthoMCL, Gcluster writes one FASTA proteome per input genome and uses the genome ID as the taxon unit in its internal genome-to-gene map. FASTA headers remain unique gene IDs. The OrthoMCL adapter validates that each taxon file is non-empty and gene IDs are unique across the input set; it does not collapse identical sequences. `orthomcl_parameters.json` records `sequence_deduplication=false` and `identical_sequence_records_retained=true`.

Important interpretation: when several assemblies are strains of the same named species, the current Gcluster OrthoMCL adapter treats each input genome as a separate taxon. This is suitable for genome/strain-level comparisons, but it is not the same as combining all strains into one species-level proteome.

## Functional family legend

New option:

- `--legend-function`: append a concise family-level function to each protein-family legend entry.
- `--no-legend-function`: explicitly disable it.
- Default: off.

The web form also exposes this checkbox. The family function is inferred from the non-anchor flank members: specific ARG/VF reference annotations take priority when present; otherwise the most frequent informative CDS product is used, with gene name and generic product fallback. If enabled, filtered/uncolored/singleton families are listed individually in the legend rather than collapsed into a single generic category. Unassigned non-family genes remain grouped. The standalone legend can therefore become large when many families are present.

The function summary is written to `09_Figures/family_functions.tsv`; `gene_family_colors.tsv` also includes `family_function`, `function_source`, `function_support` and `function_members`. The offline HTML report links to the function table.

Examples:

```bash
# Run with family functions in SVG and HTML legends
perl Gcluster.pl run -d genomes -db goi.faa --cluster-tool orthomcl --legend-function -t 30 -o result_with_functions

# Add function annotations when replotting an existing project
perl Gcluster.pl plot -o result --legend-function

# Explicitly hide family functions
perl Gcluster.pl plot -o result --no-legend-function
```

## Validation

- `tests/alpha20_test.py`: 4 tests for scope resolution/runtime report, local OrthoMCL exact-sequence retention and taxon-separated proteomes, functional legend summaries, and CLI toggles.
- `tests/orthomcl_parameters_test.py`: 7 tests, including input-record retention metadata.
- Regression tests: alpha.19 flank ranking, alpha.18 annotation policy, alpha.17 homology defaults, smoke pipeline, functional backend and AMRG_TOOL synthetic integration.
- These tests use mocked OrthoMCL invocation for the taxon/sequence-preservation test; no full external OrthoMCL, DIAMOND, or MCL biological run is claimed by this unit test.
