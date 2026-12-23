# Protocol for the batched fitting core

This plan was written before the new core was compared with R. It says what is
compared, with which limits, and what counts as a failure. The general rules are in
[acceptance.md](acceptance.md).

## Data

Synthetic counts from [data.R](../reference/core/data.R), committed with DEXSeq's
results: two groups (4 and 3 samples), two groups with a batch (4 and 4), 2 against
2, 2 against 3, three groups of 3, two groups with a numeric covariate (4 and 4), and
3 against 3 sparse transcripts. One gene in eight has a real change, and every third
such change is a complete switch. No row is removed for low counts, except rows
without any read in the sparse set.

The complete Pasilla table of 70,463 bins and 7 samples from pasilla 1.40.0, with and
without the library type as covariate. The data stay outside the repository.

R 4.6.1, DEXSeq 1.58.0 and DESeq2 1.52.0. [fit.R](../reference/core/fit.R) runs each
set twice: with DEXSeq's defaults, and with `fitType = "mean"` and no independent
filtering.

## Limits

**Same inputs, same calculation.** Exonara gets R's final dispersions, or R's raw
dispersions.

| Step | Limit against R |
| --- | --- |
| Size factors | 1e-12 relative |
| Statistic from R's final dispersions | 1e-5 + 1e-5 relative |
| The same for bins fitted by the fallback optimizer | 1e-3 + 1e-3 relative |
| p-value from R's final dispersions, where R's statistic is 0.01 or more | 1e-4 + 1e-4 relative |
| Trend coefficients or mean from R's raw dispersions | 1e-6 relative |
| Prior variance from R's raw dispersions | 1e-6 relative |
| Final dispersion from R's raw dispersions | 1e-6 + 1e-3 relative |
| Outlier flags from R's raw dispersions | identical |

A statistic near zero has a steep p-value. Below 0.01 only the statistic is judged.

**The whole run, from counts to calls.**

- The same bins are tested, and the same adjusted p-values are missing.
- The same bins have an adjusted p-value below 0.1, and below 0.05.
- The same genes have a q-value below 0.1.
- The same trend type is used. If R falls back to a local regression, the default run
  of that data set is reported but not judged, because Exonara uses the mean instead
  (`trend-fallback`). The run with the mean trend is still judged.

**The remaining numerical differences.** The raw dispersion search has decisions that
depend on rounding, so R differs from itself when its samples are reordered. For each
synthetic set R runs in 20 recorded random orderings. The number of raw dispersions
that differ by more than 1e-6 + 1e-4 relative must not exceed the larger of R's worst
ordering and 1% of the bins. The largest differences of raw and final dispersions,
p-values and adjusted p-values are reported next to R's own. Any that is larger than
R's is listed as a real difference. Pasilla is not reordered at full size. There the
1% limit applies.

**Batches.** Results are identical for batches of 1, 7, 1,000 and 4,096 bins.

A failed limit is reported as failed. Limits are not changed afterwards.

The archived comparisons keep their own limits and reports. They are repeated with
`fit_type="mean"` and `independent_filtering=False`, and the new results are stored
next to the old ones.

## Addition of 2026-12-23: scaled covariates and other checks after review

A review found that a numeric covariate far from zero, such as a year, breaks the fit.
Exonara will therefore center numeric covariates and divide them by their standard
deviation, as `scale()` does in R. These checks were written before the changed code was
compared with R. The limits above stay as they are.

- New data set `narrow-age`: two groups of 4 with ages from 58 to 64. DEXSeq gets the
  ages after `scale()`, Exonara gets them as they are. All limits above apply.
- The `numeric` set keeps its R results, which were made without scaling. All limits above
  still apply. If one fails now, it is reported as failed.
- Adding 2018 to a numeric covariate must not change which bins are tested or called, and
  statistics may move by at most 1e-6 + 1e-6 relative.
- `alpha=0.05` from R's raw dispersions: the same adjusted p-values are missing and the
  same bins are below 0.05 as with `alpha = 0.05` in R, in every synthetic set.
- The same calls from R's raw dispersions: missing adjusted p-values and calls at 0.1 and
  0.05 agree in every synthetic set.

The review had already found, before this addition, that the limit for the fallback
optimizer fails on the test data in `fallback.csv`, and that no other data set has such
bins. The report will show both. A limit with no bins to judge is shown as not judged, not
as passed.
