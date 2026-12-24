# Validation evidence

## Current core

[The protocol](core-protocol.md) sets the data and limits, and
the results are in the reports for the [synthetic data](../reference/core/report.md)
and for [Pasilla](../reference/core/pasilla-report.md). To repeat the synthetic
comparison without R, use the committed R results:

```sh
python reference/core/compare.py reference/core/fixtures reference/core/fixtures NEW_DIR
```

It exits 1, because the limit for the second optimizer
[fails on the data made for it](acceptance.md#current-core).

To make the R results again, with the pinned R packages:

```sh
work=$(mktemp -d)
Rscript --vanilla reference/core/data.R "$work"
Rscript --vanilla reference/core/fit.R "$work" two-group "$work" 20
```

Add `scale` at the end for `narrow-age`, whose ages R gets after `scale()`.

For Pasilla, make the input with [pasilla.py](../reference/core/pasilla.py) from
`pasilla_1.40.0.tar.gz`, then run `fit.R` and `compare.py` on it.
[fallback.R](../reference/core/fallback.R) makes the test data for bins whose usual fit
does not converge, and [prior_tables.R](../reference/core/prior_tables.R) the stored
simulation for small designs.

## Fold changes, counting bins and readers

[The protocol](output-protocol.md) sets the limits. The results on 2026-12-23:

**Fold changes.** The [report](../reference/fold_changes/report.md) covers nine synthetic runs
and the full Pasilla table. The limits against DEXSeq's converged fits pass, apart from one
bin. Several limits against DEXSeq as released [fail](acceptance.md#fold-changes). On one core DEXSeq used 202 s of
processor time for the Pasilla fold changes and Exonara 0.2 s. To repeat the synthetic part
from the committed R results, which exits 1 because of the failed limits:

```sh
python reference/fold_changes/compare.py reference/fold_changes/fixtures NEW_DIR \
    reference/core/fixtures reference/fold_changes/fixtures
```

[fit.R](../reference/fold_changes/fit.R) makes the R results, and
[large_gene.R](../reference/fold_changes/large_gene.R) the data with one large gene.

**Counting bins.** Files made by DEXSeq's script with HTSeq 2.1.2, against
`flatten_annotation`:

| Annotation | Overlapping genes | Bins | Bins that differ |
| --- | --- | ---: | ---: |
| [Hand-made GTF](../reference/annotation/hand.gtf) | joined / apart | 22 / 18 | 0 / 0 |
| Fly, rebuilt from the flattened file in pasilla | joined / apart | 70,463 / 70,463 | 0 / 0 |
| Human CHM13, 520,897 exon lines | joined / apart | 242,061 / 234,010 | 0 / 0 |
| Ensembl 116, human, as published | joined / apart | 1,176,187 / 1,132,487 | 0 / 0 |
| GENCODE 50, human, as published | joined / apart | 1,172,852 / 1,129,164 | 0 / 0 |

The order of the lines was the same too. The order of names within joined genes and
transcript lists differs, because DEXSeq's script changes it from run to run. The fly file
already has joined genes, so it does not test the joining. The human annotation is a GFF3
file with GENCODE transcripts mapped to CHM13; its exon lines were rewritten as GTF for both
tools. A gene on two chromosomes or strands stops both tools.
The fly and human files are not in this repository.

**Readers.** All 70,463 bins of the seven Pasilla count files, with their genes, positions and
transcripts, are identical to `DEXSeqDataSetFromHTSeq`
([script](../reference/readers/compare.py)). So are 8 files counted with HTSeq 2.1.2 and 23 files
of parathyroid cultures. `read_featurecounts` gives the counts of a run of featureCounts 2.1.1 on
eight BAM files ([script](../reference/real/featurecounts.py)).

## More real data, Bioconductor 3.24 and false calls

[The protocol](real-data-protocol.md) sets the data and limits. The results on 2026-12-23:

- [Two more real data sets](../reference/real/report-2026-12-23.md), from count files to fold changes.
  Every call agrees with DEXSeq; some limits for fold changes fail.
- [Bioconductor 3.24](../reference/bioc-3.24/report-2026-12-23.md). DEXSeq 1.60.0 gives the results of
  1.58.0 on Pasilla, the synthetic sets and HNRNPC, except for bins that need the second optimizer.
  Parathyroid was not run with it.
- [False calls in real data](../reference/null-real/report-2026-12-23.md), with 200 random splits of normal
  skin samples and what common remedies change.

Each report says how to repeat it. The data are not in this repository.

## Older code

The scalar code of 0.1.0rc2 is kept in `tests/scalar_model.py`. The tests compare the
current core with it and run the old checks on it.

**The sections below describe 0.1.0rc2**, except where they say otherwise. Their
comparisons were repeated with the current core, `fit_type="mean"` and
`independent_filtering=False`:

| Comparison | 0.1.0rc2 | Current core | Report |
| --- | --- | --- | --- |
| Synthetic fixture, 72 tested bins | passes | passes, statistics within 1e-10 | [JSON](../reference/comparison-report-2026-12-23.json) |
| Pasilla, fixed dispersion | 1 p-value outside | passes | [report](../reference/pasilla/report-2026-12-23.md) |
| Pasilla, estimated dispersion | 5 dispersions, 1 statistic and 1 p-value outside | passes | the same |
| Simulation, 24 original seeds | 6 fail, 424 dispersions outside | **4 fail, 280 outside** | [CSV](../reference/simulation/results-2026-12-23.csv) |
| Simulation, 24 additional seeds | 3 fail, 141 outside | **5 fail, 350 outside** | [CSV](../reference/simulation/holdout-2026-12-23.csv) |

No call at 0.05 differed from R in any of them. The simulation failures are explained
[here](support-matrix.md#current-code).

## Synthetic fixture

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

This synthetic fixture is deliberately limited and does not establish
all-model parity. The [sparse boundaries](#sparse-boundaries), the
[simulation study](../reference/simulation/README.md) and the
[Pasilla benchmark](#pasilla-exon-bins) below extend it. The 0.1.0rc1
evidence is summarized in [release-0.1.0rc1.md](release-0.1.0rc1.md).
Reproduction has been checked on Linux x86-64 only.

## Sparse boundaries

Run `Rscript --vanilla reference/sparse/generate.R` and
`python -m pytest -q tests/test_sparse.py`. The synthetic CSV stores
the input, labels and DEXSeq results. Use R 4.6.1, DEXSeq 1.58.0 and
DESeq2 1.52.0, unit size factors and fixed dispersion 0.2. Samples 1–3
are controls and 4–6 are treated. Independent and Cook's filtering are off.

The table shows 0.1.0rc2. The current core tests all 12 bins, agrees with DEXSeq on each
within the same tolerances and makes the same four calls.

| Bins | DEXSeq | Exonara 0.1.0rc2 |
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

## Pasilla exon bins

This run follows the [Pasilla protocol](pasilla-protocol.md) as merged in
#8 (last changed in 229b601) without deviations. The data stay external.
Only the comparison reports are archived.

```sh
work=$(mktemp -d)
curl -fL https://bioconductor.org/packages/3.23/data/experiment/src/contrib/pasilla_1.40.0.tar.gz -o "$work/pasilla.tar.gz"
python reference/check_pasilla.py "$work/pasilla.tar.gz" "$work/input"
Rscript --vanilla reference/pasilla/generate.R "$work/input" "$work/r"
python reference/pasilla/compare.py "$work/input" "$work/r" "$work/report"
```

[generate.R](../reference/pasilla/generate.R) runs both arms in R 4.6.1
with DEXSeq 1.58.0 (847ca9b) and DESeq2 1.52.0 (16aeab6). It records
warnings, session information, input MD5 sums and the R raw and MAP
iteration counts, GLM convergence flags and minimum fitted means.
[compare.py](../reference/pasilla/compare.py) checks the input hashes,
requires identical bin IDs, order and gene mapping, and writes
[report.json](../reference/pasilla/report.json) and
[report.md](../reference/pasilla/report.md). It exits 1 if either arm fails.
`tests/test_pasilla.py` rejects swapped, dropped, shifted, duplicated and
regrouped bins and statistics moved to a neighbouring bin.

| Arm | Result | Bins outside budget | Discoveries R / Python / shared |
| --- | --- | --- | ---: |
| Fixed 0.2 | FAIL | p-value 1 | 0 / 0 / 0 |
| Estimated, prior variance 0.25 | FAIL | dispersion 5, LRT 1, p-value 1 | 67 / 67 / 67 |

All 25,353 bins were valid in both tools. Neither had missing p-values,
zero exon or other counts, unconverged GLM fits or fitted means below 0.5.
Size factors agreed within 4.5e-16. No R final dispersion exceeded 8, so
the omitted wrapper cap did not apply. BH sets were identical in both arms
and no outlier was flagged.

The fixed arm fails on FBgn0013749:001. Its statistics are 1.7e-8 in
Python and 7.7e-9 in R, within the LRT budget. Near zero the χ² tail
changes steeply, so the p-values 0.999897 and 0.999930 differ by 3.3e-5.

The estimated arm fails the dispersion gate, as the protocol expected.
Five final dispersions are outside it, with a maximum absolute difference
of 2.6e-5 and relative 0.0021. The trend differs by 1e-9. Ten raw
estimates are outside the same budget, with a maximum difference of 0.0011.
Five of those ten ended in the grid in at least one tool. R used the grid
for an inferred 301 bins and Python for 299, with six disagreements. The
largest final difference, FBgn0041171:005, carries the only LRT and
p-value failures (1.1286 against 1.1301 and 0.2881 against 0.2878). Its raw
search did not use the grid in either tool. The LRT, p-value and BH results
of this arm are conditional on the failed dispersion gate.
Both failures are recorded as a
[known limitation](support-matrix.md#pasilla-real-data).

Two independent runs from the archive gave identical R outputs and reports.
These are exon-level BH results over correlated bins of the same genes.
They make no claim about gene-level error control. The filter keeps bins
with at least ten counts per library, so rare and absent bins are not
covered. One knockdown experiment with two libraries per group is a single
real-data check, not a general accuracy estimate.
