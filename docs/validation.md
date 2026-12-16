# Validation evidence

`reference/generate.R` runs actual DEXSeq and DESeq2. The generated counts, sample
design, size factors, dispersion components, fixed-dispersion results,
estimated-dispersion results, version metadata, and session information are
committed under `reference/fixtures/`. Inputs are synthetic, generated with R seed
20261022, with an explicit strong usage change and a high-dispersion outlier.
Both rejected and non-rejected BH decisions and retention of the dispersion
outlier are checked. No human or restricted research data are included.

Run from the repository root, with DEXSeq, DESeq2, and jsonlite installed:

```sh
Rscript reference/generate.R
python reference/compare.py
python -m pytest
```

Use `R_LIBS_USER` to point R at a separately managed library when needed. Package
versions and platform are recorded in the fixture metadata; pin those versions
to reproduce this reference. The source audit also records official release
revisions and SHA-256 hashes. No R installation is needed for routine Python CI,
which compares against committed outputs.

Two comparisons separate the layers of inference:

1. Known dispersion 0.2 isolates size-factor estimation and the paired full/reduced
   negative-binomial likelihood-ratio test.
2. Estimated dispersions exercise count-to-result behavior with DEXSeq's mean
   trend, empirical prior variance, MAP shrinkage, and LRT.

The report records maximum absolute error and RMSE for dispersion, statistics,
p-values, and BH-adjusted values, along with missing-value and 0.05 BH-decision
agreement. Fixture hashes prevent ambiguous provenance. Python-generated
comparison results are not used as the reference test oracle.

The fixed-dispersion tests allow absolute statistical error 1e-6 and p-value error
2e-6. End-to-end tests allow absolute statistical error 1e-4 and p-value error
3e-6, with relative tolerance 1e-4. Small absolute tolerances matter for near-zero
statistics and near-one p-values; relative checks are retained for effectful
tests. These are regression thresholds for this fixture and its known optimizer
differences, not universal scientific tolerances.

Additional tests verify sample-label alignment, condition reversal, identical
tests for complementary bins, a gene-expression-only change with unchanged exon
usage, missing/invalid inputs, insufficient replication, zero bins, and complete
separation. Excluded sparse cases do not acquire fabricated p-values.

Before wider research use, validate against real datasets, more library-size and
dispersion regimes, known null simulations, rejection behavior, optimizer
failures, and external reproducibility on supported platforms. The current
synthetic fixture is deliberately limited and does not establish all-model parity.

## Sparse boundaries

Run `Rscript --vanilla reference/sparse/generate.R` and
`python -m pytest -q tests/test_sparse.py`. The synthetic CSV stores
the input, labels and DEXSeq results. Use R 4.6.1, DEXSeq 1.58.0 and
DESeq2 1.52.0, unit size factors and fixed dispersion 0.2. Samples 1–3
are controls and 4–6 are treated. Independent and Cook's filtering are off.

| Bins | DEXSeq | Exonara |
| --- | --- | --- |
| absent | missing | zero_exon_or_others |
| validA/B in the same gene | discoveries | both discoveries |
| emptyA/B | finite | zero_gene_sample |
| separateA/B | discoveries | condition_boundary |
| belowA/B | finite | fitted_mean_below_supported_floor, minimum about 0.308 |
| aboveA/B | finite | valid, minimum about 0.588 |
| nullA/B | finite | valid |

R has 12 finite tests and four calls. Exonara has six and two. Compare
the six common statistics and p-values at the original fixed-dispersion
tolerances. Check each complete BH adjustment independently, then recompute
R BH on the shared six bins. Both GLM likelihoods are finite on each
attempted pair. Injected optimizer failure or nonfinite likelihood at validA
reduces the Python family to five and leaves validB significant. Those are
fault-injection tests, separate from the observed R results. A shifted gene
mapping and a fabricated zero p-value on an excluded bin must fail validation.
