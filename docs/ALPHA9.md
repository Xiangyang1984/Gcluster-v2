# Gcluster v2.0-alpha.9 — unified tree interface

## Tree engine selection

`--tree none` (default), `--tree pubAutoTree`, `--tree iqtree2`, `--tree import`, `--tree similarity`. Engine names are case-insensitive. Old `core`, `marker`, `ani` spellings remain compatible. All executable paths remain in the root `program_paths.conf`; the bundled pubAutoTree executables are not reinstalled. Use the existing `gcluster2` environment.

| Engine | Method | Input | Relevant parameters |
|---|---|---|---|
| pubAutoTree | `--pubautotree-method core` (default) | Global single-copy homolog families | `--core-percent`, `--tree-family-source`, `--tree-cluster-tool`, `--tree-sequence`, `--tree-sites`, `--tree-alignment`, `--tree-model-selection`, `--tree-model`, `--tree-recombination`, `--tree-display` |
| pubAutoTree | `--pubautotree-method marker` | GTDB marker proteins | `--tree-model-selection`, `--tree-model`, `--tree-taxonomy`, `--tree-marker-infer` |
| pubAutoTree | `--pubautotree-method tani` | Genome nucleotide sequences | `--tree-taxonomy`, `--pubautotree-profile` and configured ANI resources |
| IQ-TREE2 | native core | Global single-copy homolog families | `--core-percent`, `--tree-family-source`, `--tree-cluster-tool`, `--native-tree-sequence`, `--native-tree-alignment`, `--native-tree-model`, `--native-tree-bootstrap` |
| import | Newick | Existing host tree | `--tree-file` |
| similarity | context dendrogram | GOI-specific complete genomic contexts | `--similarity-method`, `--similarity-statistics`, `--max-similarity-types`, `--max-sequence-types`, `--similarity-output`, etc. |

## Examples (append to `perl Gcluster.pl -d genomes -db goi.faa -o result -t 30`)

Use distinct output directories for each run.

```bash
--cluster-scope global --cluster-tool orthomcl --tree pubAutoTree --pubautotree-method core --tree-family-source shared --core-percent 95 --tree-sequence protein
--cluster-scope global --tree pubAutoTree --pubautotree-method core --tree-sequence nucleotide --tree-alignment codon --tree-sites all --tree-model auto
--cluster-scope global --tree pubAutoTree --pubautotree-method core --tree-sequence nucleotide --tree-sites snp --tree-recombination clonalframeml --tree-display filtered
--tree pubAutoTree --pubautotree-method marker
--tree pubAutoTree --pubautotree-method tani
--tree pubAutoTree --pubautotree-method core --pubautotree-additional-methods marker,tani
--tree iqtree2 --native-tree-sequence protein --native-tree-model MFP --native-tree-bootstrap 1000
--tree import --tree-file host.nwk
--tree similarity --similarity-method nucleotide --similarity-statistics all --collapse none
```

Core options: protein/nucleotide; all/snp (SNP only for DNA); muscle/mafft/codon (codon requires nucleotide; MAFFT protein alignment followed by codon backtranslation, excluding inconsistent CDS/protein pairs and rechecking occupancy). `--tree-model auto` uses LG+G for protein and GTR+G for DNA; default custom profile may be overridden by compatible explicit options. Model selection choices: custom, modelfinder, modeltest-ng, jmodeltest, prottest, jmodeltest-prottest. ClonalFrameML requires nucleotide and filtered display requires ClonalFrameML. Optional raw 16-field `--pubautotree-profile` is accepted; use the matching SNP/GENE/ANI template in `program_paths.conf`. The CLI occupancy overrides the profile occupancy; external genome quality filtering in the raw profile is rejected. The primary method gets typed overrides; additional distinct methods use their respective configured profiles and shared occupancy/family plan. The raw profile remains a compatibility mechanism, not an alternative homology engine. Native model defaults MFP; bootstrap defaults 0, or specify >=1000. Native options are not pubAutoTree options.

## Computation reuse and results

Global compatible families are reused once; local families are never treated as host-wide core families. Core build shares prepared gene data; marker and tANI do not trigger extra whole-genome clustering. Marker identification can independently predict/search markers. Host trees use all valid genomes. Core absence or absence of informative sequence for a genome is recorded in `05_Phylogeny/tree_status.json`; side analysis continues. Other tool/data errors remain explicit failures. Multiple pubAutoTree methods are saved under `05_Phylogeny/additional/`; `tree_runs.json` lists requested modes and status. Primary host tree is `genome_tree.nwk`; original/filtered trees, when generated, remain separate. Primary tree controls default host ordering. Additional trees get separate joint SVGs. No fake host tree for unavailable cases.

`--tree similarity` reuses the selected context metric and its average-linkage tree, not a second clustering job or host tree engine. `--sort auto` becomes `similarity`; explicit `--sort phylogeny` is invalid for this engine. All complete comparable regions for the same GOI are included via metric-specific representatives and membership. Identical keys have one leaf; partial regions are excluded. No single tree across different GOIs. The Newick files, membership and status are in `06_Similarity/context_tree_*.nwk`, `*_members.tsv`, `context_tree_index.tsv`, `context_tree_status.tsv`; SVGs are `09_Figures/Gcluster_similarity_*.svg`. Approximate sorting above the exact cap does not produce a dendrogram. `--tree none` still computes ordinary similarity results (and can output context dendrograms) as before. Recompute the selected similarity tree with `perl Gcluster.pl similarity -o result --similarity-method protein --sort similarity`; plot-only cannot change the computed metric. Dendrograms are similarity relationships, not inferred host evolutionary ancestry. Host and context dendrograms may coexist when a host tree engine is selected.

## Checks and limitations

`perl Gcluster.pl check --tree pubAutoTree --pubautotree-method core` (or marker/tani), `check --tree iqtree2`, `check --tree similarity`. The web form exposes engine-specific typed options; validation is shared with CLI. Raw profiles and advanced limits are controlled at the server/CLI. Real external tools and reference databases still need validation in the target environment. No guarantee of all Conda packages solving together. Legacy pubAutoTree shell paths must remain ASCII without spaces/metacharacters. New tests use real Python/Perl control flow and mocked third-party inference tools; no claim of real biological tree validation.
