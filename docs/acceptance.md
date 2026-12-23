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

New engines are compared with 3.24 first. The 3.23 results stay in the
repository as a second check. **No comparison with 3.24 has been run yet.**
Reading the sources, only the HTSeq reader changed between these two DEXSeq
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
  judgement. Limits for the new engines have not been set yet.

## Differences on purpose

A difference from DEXSeq is accepted only if it is on this list. The list
describes 0.1.0rc2. Most entries are gaps to be closed, not improvements.

| Name | Exonara 0.1.0rc2 | DEXSeq 1.58.0 |
| --- | --- | --- |
| `mean-trend` | One trimmed-mean dispersion trend | Parametric trend by default |
| `small-design-prior` | Asks for `prior_variance` at 3 or fewer residual degrees of freedom | Estimates it by simulation |
| `zero-group` | `condition_boundary`, no result | Tested |
| `low-fitted-mean` | Fitted means below 0.5 give no result | Tested, with fitted means held at 0.5 or more |
| `failed-fit` | A fit that does not converge gives no result | A second optimizer is tried |
| `one-sample-group` | Refused; each group needs two samples | Accepted |
| `zero-gene-sample` | No result when the gene has no reads in one sample | Tested |
| `no-filtering` | BH over all finite p-values | Independent filtering before BH by default |
| `odds-ratio` | Log2 odds of this exon against the others | Exon fold changes from a separate model |
| `optimizer` | Newton steps without a penalty | Fisher scoring with a small ridge penalty |
| `negative-statistic` | Tiny negative test statistics become zero | Kept as computed |
| `match-by-name` | Sample labels must agree and are matched | Sample table is used in the order given |

The four rows that give no result fail the second judgement on any data that
contains such features. They also affect the third. `zero-group` and
`zero-gene-sample` bins are left out of the shared dispersion trend, so the
dispersions and p-values of the bins that are tested move too. In seven comparisons
on human transcript counts, 94% to 100% of the tested bins had a final dispersion
more than 1e-6 plus 1e-4 relative away from DEXSeq with the mean trend. Part of that
shift comes from different first dispersion estimates, mostly in bins with low
fitted means. No reordering check has been run on these data.
[Measured numbers](support-matrix.md#bins-returned-as-missing) are in the support
matrix.

## Real differences without an explanation in R's noise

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

See the [known limitations](support-matrix.md#known-limitations) for the details.
