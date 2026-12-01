# Gcluster v3 — alpha.16

## OrthoMCL defaults restored to original Gcluster v1

This update is based on the complete `Gcluster_alpha15_download.zip` package and
the user-supplied original `Gcluster.tar.gz`. A source comparison identified
that alpha.15 constructed the OrthoMCL cutoff from `--evalue`,
`--family-identity`, and `--family-coverage`. Those settings belong to GOI
detection and generic engines; they do not match the original Gcluster v1
OrthoMCL defaults.

### 1. Original parameters verified in `Gcluster.tar.gz`

The original `Gcluster.pl` defines:

```text
homologous_gene_cutoff = 1e-5,0,50,0
MCL inflation = 1.5
```

The four cutoff fields are:

1. E-value: `1e-5`
2. Protein identity: `0`
3. Coverage: `50` percent
4. Minimum alignment length: `0`

The original `OrthoMCL_analysis.pm` applies coverage as the proportion of the
shorter protein covered by the combined non-overlapping HSP span. The fourth
field is parsed and passed to `blast_parse`, but the original module does not
use it as an active filtering condition.

The original BLASTP workflow runs each genome's search with one BLASTP thread
and uses up to `-m` genome jobs concurrently. Its source spells the 100,000-hit
limit as `-num_alignments 100000` while requesting tabular `outfmt 6`. NCBI's
BLAST+ manual specifies `-max_target_seqs` for tabular output and notes that it
is not compatible with `-num_alignments`; alpha.16 therefore uses
`-max_target_seqs 100000` to preserve the intended 100,000-target cap with a
valid tabular-output option. The original MCL invocation sets inflation to
`1.5` and does not set `-te`, so MCL uses its default single-thread execution.

### 2. alpha.16 behavior

| Parameter | alpha.16 default | Compatibility |
|---|---:|---|
| Search backend | BLASTP | Same as v1 |
| E-value | `1e-5` | Same as v1 |
| Identity | `0%` | Same as v1 |
| Coverage | `50%` of shorter protein | Same definition as v1 |
| Minimum alignment length | `0` | Same legacy field; not actively applied by v1 |
| BLASTP target limit | 100,000 per query | Preserves the original intended target cap using BLAST+'s tabular-compatible `-max_target_seqs` option |
| BLASTP threads per worker | 1 | Same as v1 |
| Maximum concurrent genome searches | `-t` | Same job-parallel model as v1 |
| MCL inflation | `1.5` | Same as v1 |
| MCL threads | 1 | Same as v1 default |

The new independent option is:

```bash
--orthomcl-cutoff 1e-5,0,50,0
```

The default is exactly this value. It is deliberately independent of:

- `--evalue`: GOI/reference detection E-value
- `--family-identity`: generic cutoff for tools such as MMseqs2/Linclust
- `--family-coverage`: generic cutoff for tools such as MMseqs2/Linclust

These generic values no longer change OrthoMCL. `--inflation` remains the MCL inflation option and defaults to `1.5`.

### 3. Recommended command

To reproduce the original Gcluster local-context OrthoMCL workflow:

```bash
perl Gcluster.pl -d genomes -db interested_gene.fasta -o result_orthomcl -t 30 \
  --cluster-tool orthomcl \
  --cluster-scope local \
  --orthomcl-search blastp \
  --orthomcl-cutoff 1e-5,0,50,0 \
  --inflation 1.5
```

`--cluster-scope auto` also resolves to `local` for OrthoMCL. The original Gcluster
extracted the proteins in the genomic-context windows before clustering; using
`local` is therefore the matching scope. `global` remains an alpha feature and
is not the original v1 analysis scope.

### 4. Optional DIAMOND backend

`--orthomcl-search diamond` remains available as an alternative search backend.
It uses the same downstream OrthoMCL graph-inference code and cutoff fields,
but DIAMOND is not the original v1 BLASTP search engine. Do not describe DIAMOND
results as a strict reproduction of the original BLASTP results.

### 5. Parameter audit output

Each OrthoMCL run now writes:

```text
04_Gene_Families/orthomcl_parameters.json
```

This records the actual search backend, cutoff fields, shorter-protein coverage
definition, target cap, search thread model, MCL inflation and MCL thread count.
This provides a direct check that the intended settings were used.

### 6. Regression tests

The new test suite checks:

- CLI defaults match `1e-5,0,50,0`, BLASTP and inflation 1.5.
- OrthoMCL does not inherit GOI `--evalue=1e-10` or generic family 50/70.
- Explicit `--orthomcl-cutoff` overrides are passed unchanged.
- Invalid cutoff strings and out-of-range values are rejected.
- The Perl engine uses one BLASTP thread per worker and one MCL thread.
- The existing BLASTP/DIAMOND mocked integration tests still pass.

Run:

```bash
python tests/orthomcl_parameters_test.py
python tests/alpha3_test.py OrthoMCLTests
python tests/alpha15_test.py
python tests/smoke_test.py
```

The regression tests validate parameter wiring and mocked engine execution.
A full biological equivalence benchmark against the original Gcluster v1 on
the same annotated input genomes and identical local context set is still
required before claiming identical ortholog-family membership on real data.
