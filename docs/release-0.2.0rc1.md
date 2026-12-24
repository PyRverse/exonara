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

Compared with DEXSeq 1.58.0 and DESeq2 1.52.0 in R 4.6.1. Limits were written down first.

| What | Result |
| --- | --- |
| Test, [Pasilla](../reference/core/pasilla-report.md), 52,319 tested bins | Every limit passes, all calls agree: 233 exons and 157 genes at 0.1 |
| Test, [eight synthetic sets](../reference/core/report.md) | Every limit passes, all calls agree |
| Test, [HNRNPC and parathyroid](../reference/real/report-2026-12-23.md), human, up to 418,621 tested bins | Every limit passes, all calls agree |
| [Fold changes](acceptance.md#fold-changes) | Agree with DEXSeq's converged fits to 2e-6. Other limits fail, see below |
| [Counting bins](validation.md#fold-changes-counting-bins-and-readers) | Identical on Ensembl 116, GENCODE 50 and four other files |
| Readers | Identical on Pasilla, HNRNPC and parathyroid files and a run of featureCounts |
| [DEXSeq 1.60.0 and DESeq2 1.54.2](../reference/bioc-3.24/report-2026-12-23.md) | The same calls on Pasilla, the synthetic sets and HNRNPC. Not run on parathyroid, the largest set. Bins that need the second optimizer can differ |

## Known failures

These limits were written down beforehand and failed. They are kept as they are, and
[the list of differences](acceptance.md#real-differences-without-an-explanation-in-rs-noise)
explains them.

- **Second optimizer.** Of 63 bins made to need it, 12 have another statistic than in R, by up to 3.9.
  Against DESeq2 1.54.2 it is 16, by up to 16.4. No p-value crosses 0.05.
- **Fold changes against DEXSeq as released.** On Pasilla 1.8% and on parathyroid 2.3% differ by more than
  0.001 instead of at most 1%, because DEXSeq stops its fits early.
- **Fold changes against DEXSeq's converged fits.** 6 bins with 2 or 3 reads differ by 1e-6 to 2e-6.
- **Missing fold changes.** Where a gene has no reads in one group, or only one exon can be
  compared, Exonara gives none on purpose and DEXSeq gives a number.
- **Simulated dispersions.** 4 of 24 original and 5 of 24 additional
  [seeds](validation.md#older-code) are outside the limits of 0.1.0rc2. No call differs.

## Limits

- **Small studies give too many false calls**, as in DEXSeq. At an adjusted p-value of 0.05,
  [83% of random splits of real skin samples](../reference/null-real/report-2026-12-23.md) had a false exon
  call with 3 against 3 samples and 57% with 5 against 5. That is with 1,000 random genes. With all 9,591
  usable genes, 10 of 10 and 9 of 10 splits had false calls, up to 4,436 (Exonara only). In [simulated
  data](../reference/null/report-2026-12-23.md) it was 30% and 23%. No remedy we tried brings this to 5%.
- Missing: read counting, the local dispersion trend, fold changes along a numeric variable,
  interactions, formulas, the MA plot, the dispersion plot and the HTML report.
- Comparisons with R were run on Linux x86-64 only.

## Checks before a tag

CI must pass on the release commit: the test suite with the oldest and the newest supported
versions, Ruff, and both archives in clean environments. The release workflow also tests
Windows and macOS before anything is published.

The README becomes the page on PyPI and cannot be changed there afterwards. No check looks at its
text, so before the tag:

- remove "not yet released" and "not on PyPI yet" from the README, this page, the changelog, the
  [tutorial](tutorial.md), the [support matrix](support-matrix.md) and
  [Coming from DEXSeq in R](coming-from-r.md), and update what they say about the version on PyPI;
- replace the `git+https` install commands in the README and the tutorial by the one for PyPI;
- add the date to the changelog.

`git grep -nE "yet released|released yet|PyPI yet|PyPI has|git\+https" -- "*.md"` finds the places.

## Review

**Not independently reviewed.** No statistician outside the project has reviewed the method, the
code or these comparisons. Matching DEXSeq is not evidence that errors are controlled.
