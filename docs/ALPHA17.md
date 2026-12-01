# Gcluster v3 alpha.17

## Homology parameter audit

Native tools receive only required I/O, resource and workflow parameters, plus explicit supported overrides. Installed versions determine omitted native defaults. See `00_Project/logs` and `04_Gene_Families/family_engine_parameters.json` for effective overrides. OrthoMCL additionally writes `orthomcl_parameters.json`.

| Engine | Alpha.16 override | Alpha.17 policy |
|---|---|---|
| MMseqs2 / Linclust | identity 50%, coverage 70%, cov-mode 0 | omit thresholds and cov-mode unless explicitly requested identity/coverage |
| Proteinortho | identity 50%, coverage 70% | native defaults (documented 25%, 50%) |
| Roary | identity 50% | native default (documented 95%) |
| Panaroo | identity 50% | native threshold (documented 98%), mandatory strict clean-mode |
| PanTA | identity 50%, AL/AS 70%, dont-split | native thresholds and paralog splitting; preparation translation table passed |
| OrthoFinder3 | -og by default | full phylogenetic workflow; -og selectable |
| SonicParanoid, FastOMA | no imposed identity/coverage | unchanged; FastOMA requires resources |
| PanACoTA, external | external adapter | defaults controlled by administrator adapter |
| DIAMOND+MCL | custom filters; GOI E-value reused | custom identity 50%, both coverages 70%, independent E-value 1e-5, inflation 1.5 |
| OrthoMCL | BLASTP default, single-thread MCL | DIAMOND sensitive default; legacy cutoff and inflation preserved, search and MCL parallel |

References: https://github.com/soedinglab/MMseqs2 ; https://manpages.debian.org/testing/proteinortho/proteinortho6.1.en.html ; https://academic.oup.com/mbe/article/37/3/933/5652084 ; https://github.com/gtonkinhill/panaroo/blob/master/docs/gettingstarted/params.md ; https://github.com/amromics/panta .

DIAMOND uses one all-protein query against the combined protein database, `--sensitive --max-target-seqs 0 --threads N`; BLASTP uses per-genome jobs with `min(genomes,N)` workers and `floor(N/workers)` threads per worker. MCL uses `-te N`. The OrthoMCL Perl graph construction is unchanged and serial, so total speedup depends on workload. DIAMOND is not numerically identical to BLASTP. No automatic fallback.

## Family order and colors

HGF rank = distinct genomes in the input to the selected engine, descending; ties = total distinct protein IDs descending, then smallest gene ID ascending. Multiple copies in one genome count once. Native raw group IDs are retained in native result files. Standardized membership tables are sorted by HGF and gene ID. The new prevalence TSV explicitly provides denominator (genomes with proteins in the clustering input), rank, counts and scope. Local includes GOI and flank proteins. Global includes all prepared proteins. Plots separately use unique genomes in extracted non-anchor flanks, including partial contexts, with HGF ID as tie-breaker. Global ranks can differ from flank ranks. GOI stays red and uncolored families remain white/gray. Distinct mode uses deterministic Lab maximin separation with lightness/chroma filtering; adjacency is optional. Thirty colors are a soft practical limit (auto may lower it); large palettes cannot guarantee human or color-vision-deficiency discrimination. Use --color-mode colorblind for a limited palette or explicit overrides and labels. Replot never changes assignments; recluster may change HGF IDs and GCTs, so old manual HGF overrides must be checked.

## Existing projects

`perl Gcluster.pl recluster -o result --cluster-tool orthomcl --family-native-defaults --cluster-scope local -t 30`

Switching engines resets old engine-specific settings; same-engine recluster preserves saved values unless reset requested. Explicit arguments override the reset. Replot only: `perl Gcluster.pl plot -o result --color-mode distinct --color-frequency-unit genome --color-selection top --max-colored-families 20`.

Historical ALPHA16 and earlier documents describe prior defaults and are superseded by this file.
