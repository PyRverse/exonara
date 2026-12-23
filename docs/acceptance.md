# How results are judged against R

These rules say when a comparison between Exonara and DEXSeq passes. They are
the project's own rules. No independent statistician has reviewed them.

Matching R is not evidence of error control. A faithful port also copies the
false positives of the original. See the
[small-study warning](support-matrix.md#small-studies).

## Reference versions

| | Bioconductor 3.23 | Bioconductor 3.24, released 2026-11-26 |
| --- | --- | --- |
| Use | Every comparison archived so far | Target for new engines |
| R | 4.6.1 | Recorded with each run |
| DEXSeq | 1.58.0 (847ca9b) | 1.60.0 |
| DESeq2 | 1.52.0 (16aeab6) | 1.54.2 |
| pasilla data | 1.40.0 | 1.42.0 |

New engines should be compared with 3.24 first. The 3.23 results stay in the
repository as a second check. **No comparison with 3.24 has been run yet**, because
no R library with these versions was available. The current core was therefore compared
with 3.23. Reading the sources, only the HTSeq reader changed between these two DEXSeq
releases, and on the path used here DESeq2 changed the starting value of a
fallback optimizer. That is a reading of the code, not a measured result.

## Three separate judgements

Each data set gets three answers. A pass in one does not make up for a failure
in another.

1. **Same inputs, same calculation.** Start a step from R's own values, for
   example R's dispersions for the likelihood-ratio test. The results must agree
   tightly, because no earlier difference can explain a gap.
2. **The whole run, from counts to calls.** Both tools must test the same
   features, give missing values in the same places and make the same calls at
   the stated FDR. Every feature that differs is listed.
3. **The remaining numerical differences.** These are compared with how much R
   itself moves when its samples are reordered. Report the largest difference
   and the number of affected features for both.

For the third judgement:

- Use every distinct ordering if there are fewer than 20, and at least 20
  recorded random orderings otherwise. Two against two samples have only 4
  orderings within groups, or 8 when the groups may also be swapped.
- Set the limit for each data set separately. One large jump in R on one data
  set does not loosen the limit for another.
- Count the affected features as well as the largest difference. A single
  unstable feature in R must not hide many smaller errors in Python.
- A difference larger than R's own movement is a real difference. It is listed,
  even if no call changes.

## Limits and failures

- Limits, data, filters and FDR levels are written down and committed before the
  comparison is run. The [Pasilla protocol](pasilla-protocol.md) is an example.
- Limits are not changed after seeing a result. A new rule may be added for later
  runs, but the old rule, its result and its reports stay visible.
- A failed comparison is reported as failed and its script exits with an error.
- The archived comparisons used fixed limits and did not apply the third
  judgement. The [protocol of the current core](core-protocol.md) does.

## Differences on purpose

A difference from DEXSeq is accepted only if it is on this list, which describes the
development version. The list for 0.1.0rc2 is in the
[history of this file](https://github.com/PyRverse/exonara/blob/dc52976/docs/acceptance.md#differences-on-purpose).

| Name | Exonara | DEXSeq 1.58.0 |
| --- | --- | --- |
| `trend-fallback` | If the parametric trend cannot be fitted, the mean trend, with a warning | Local regression |
| `one-sample-group` | Refused; each group needs two samples | Accepted |
| `odds-ratio` | Log2 odds of this exon against the others | Exon fold changes from a separate model |
| `match-by-name` | Sample labels must agree and are matched | Sample table is used in the order given |
| `sorted-samples` | Samples are ordered by name inside, so column order never matters | R's own order; rounding can change a few dispersions |
| `fallback-optimizer` | SciPy's L-BFGS-B. It can stop at another point than R's | R's `optim`, with the same objective, step and start |
| `stored-simulation` | DESeq2's simulated histograms for small designs are stored with the package | Simulated again in each run, with a fixed seed |
| `cooks-filter` | None | Present, but never acted in the standard designs we checked |

These entries of 0.1.0rc2 are closed: `mean-trend`, `small-design-prior`, `zero-group`,
`low-fitted-mean`, `failed-fit`, `zero-gene-sample`, `no-filtering`, `optimizer` and
`negative-statistic`.

## Real differences without an explanation in R's noise

### Current core

All nine data sets pass the [protocol of the current core](core-protocol.md), and the
Pasilla comparison below now passes its own limits. These differences remain:

| Data | Exonara against R | R against reordered R |
| --- | --- | --- |
| Full Pasilla, raw dispersions | 19 of 52,319 outside; the largest is 9.1e-6 against 1e-8 | Not run at full size |
| Full Pasilla, mean trend, final dispersions | 1,302 outside; one differs 30-fold (0.20 against 6.19), the others by at most 0.6% | Not run at full size |
| Seven synthetic sets of 542 to 834 bins | 0 to 3 raw dispersions outside | 1 to 7 outside in the worst of 20 orderings |
| Nine failing simulated seeds of 72 bins | 69 to 71 outside, by at most 0.059 | 69 to 71 outside in the worst ordering, by at most 0.059 |
| Bins with the second optimizer | Statistics of unsettled fits differ by up to several units on test data | Not run |

The [known limitations](support-matrix.md#current-code) explain them. No call at FDR 0.1
or 0.05 changed.

### 0.1.0rc2

These two results failed their limits. Reordering samples in DEXSeq 1.58.0 did
not produce differences of this size, so they are **real differences, not R
noise**, and they remain unexplained under these rules. No call at FDR 0.05 changed.

"Outside" means a final dispersion that differs by more than 1e-6 plus
1e-4 relative.

| Data | Exonara against R | R against reordered R |
| --- | --- | --- |
| Pasilla, 25,353 bins, prior variance 0.25 | 5 outside, at most 2.6e-5 absolute and 2.1e-3 relative | 0, 0, 1, 0, 0 and 0 outside in six reorderings, at most 5.9e-6 absolute and 6.4e-4 relative |
| Simulated seed 86101, 72 bins | 71 outside, at most 1.1e-4 absolute | 0 outside in all eight orderings, at most 1.1e-7 absolute |

On Pasilla the raw dispersions show the same pattern: 10 outside for Exonara and
2 to 6 for R. Six of the seven possible reorderings were run (samples 4, 3, 2, 1
is missing), so this check does not yet meet the rule above.

The [search trace](../reference/search/README.md) shows where the two programs
part. In seed 86101 they make opposite grid choices for one bin, which moves the
shared trend. On Pasilla the two largest failures come from the limit on repeated
raw searches, and no cause was found for the other three. Knowing the step does
not explain why Exonara leaves R's result when R's own reorderings do not.

**Correction, 2026-12-23: seed 86101 is R noise after all.** A
[committed script](../reference/simulation/reorder.R) repeats DEXSeq in all eight
orderings. In one of them (samples 3, 4, 2, 1) R puts 71 of 72 bins outside, by at most
1.13e-4, the same difference as Exonara 0.1.0rc2 had
([results](../reference/simulation/reordered.csv)). The exploratory check in the table
missed this ordering. The current core passes this seed.

The other five failing seeds of the original simulation (86106, 86112, 86207,
86209 and 86210) are different. R also misses the limit against itself on these,
with 69 to 72 of 72 bins outside in at least one ordering. They remain recorded
as failures. The three additional seeds that failed have not been checked this
way. The reordering runs were exploratory checks made after the original comparisons, and
their scripts are not in this repository yet.

## Recorded failures that stay visible

- [Dispersion stress study](../reference/simulation/README.md): 6 of 24 original
  seeds and 3 of 24 additional seeds failed.
- [Boundary regression](../reference/simulation/README.md#residual-df-boundary-regression):
  seed 86501 fails at 3 residual degrees of freedom.
- [Pasilla](../reference/pasilla/report.md): the fixed and the estimated arm both
  failed.
- The [repeated simulation](../reference/simulation/results-2026-12-23.csv) with the
  current core: 4 of 24 original and
  [5 of 24 additional](../reference/simulation/holdout-2026-12-23.csv) seeds failed.

See the [known limitations](support-matrix.md#known-limitations) for the details.
