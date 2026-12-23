# Release record for 0.2.0rc1

**Not released yet.** This page is prepared for the second version on PyPI. The maintainer
decides whether and when it is tagged. Exonara follows DEXSeq 1.58.0.

## What is new since 0.1.0rc2

- **DEXSeq's whole main workflow**: counting bins from a GTF file, readers for
  `dexseq_count.py` and featureCounts, the test, exon fold changes, gene q-values and the gene
  figure. The [tutorial](tutorial.md) goes through it.
- **More designs**: two or more groups, covariates such as a batch or donor, and two samples per
  group without further settings.
- **Every exon that DEXSeq tests is tested**, also those without reads in one group. A `status`
  marks results that need care.
- A batched fitting core. The full Pasilla table of 70,463 bins takes about a minute on one
  core.

The [changelog](../CHANGELOG.md) has the full list.

## Changed defaults

Results differ from 0.1.0rc2 on the same data:

| Setting | 0.1.0rc2 | 0.2.0rc1, as DEXSeq |
| --- | --- | --- |
| Dispersion trend | mean | parametric |
| Independent filtering | none | on, tuned for 0.1 |
| Exons without reads in one group or with low fitted means | left out | tested |

`fit_type="mean", independent_filtering=False` gives the first two settings of 0.1.0rc2.

## Evidence

@@EVIDENCE@@

## Known failures

These limits were written down beforehand and failed. They are kept as they are, and
[the list of differences](acceptance.md#real-differences-without-an-explanation-in-rs-noise)
explains them.

@@FAILURES@@

## Limits

- **Small studies give too many false calls**, as in DEXSeq. @@NULL@@
- Missing: read counting, the local dispersion trend, fold changes along a numeric variable,
  interactions, formulas, the MA plot, the dispersion plot and the HTML report.
- Comparisons with R were run on Linux x86-64 only.

## Checks before a tag

CI must pass on the release commit: the test suite with the oldest and the newest supported
versions, Ruff, and both archives in clean environments. The release workflow also tests
Windows and macOS before anything is published.

## Review

**Not independently reviewed.** No statistician outside the project has reviewed the method, the
code or these comparisons. Matching DEXSeq is not evidence that errors are controlled.
