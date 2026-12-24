# How results are judged against R

These rules say when a comparison between Exonara and DEXSeq passes. They are
the project's own rules. No independent statistician has reviewed them.

Matching R is not evidence of error control. A faithful port also copies the
false positives of the original. See the
[small-study warning](support-matrix.md#small-studies).

## Reference versions

| | Bioconductor 3.23 | Bioconductor 3.24, released 2026-11-26 |
| --- | --- | --- |
| Use | **Reference version** of Exonara | Second check |
| R | 4.6.1 | 4.6.1 |
| DEXSeq | 1.58.0 (847ca9b) | 1.60.0 |
| DESeq2 | 1.52.0 (16aeab6) | 1.54.2 |
| pasilla data | 1.40.0 | 1.42.0, the same counts |

**Both versions give the same results** on the full Pasilla table, the eight synthetic sets
and the HNRNPC data below, down to the last byte of the files. Exonara makes the same calls as
both. The parathyroid data were not run with 1.60.0. Two things
differ ([report](../reference/bioc-3.24/report-2026-12-23.md)):

- DEXSeq 1.58.0 cannot read the files that `dexseq_count.py` writes with HTSeq 2, because of
  the quotes in the names. DEXSeq 1.60.0 and `read_htseq` can.
- DESeq2 1.54.2 starts its second optimizer elsewhere. This matters only for bins whose usual
  fit does not converge. On test data made for that case 16 of 63 bins fail the limit, against 12
  with 1.52.0, and none crosses a p-value of 0.05.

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

A difference from DEXSeq is accepted only if it is on this list, which describes 0.2.0rc1. The list for 0.1.0rc2 is in the
[history of this file](https://github.com/PyRverse/exonara/blob/dc52976/docs/acceptance.md#differences-on-purpose).

| Name | Exonara | DEXSeq 1.58.0 |
| --- | --- | --- |
| `trend-fallback` | If the parametric trend cannot be fitted, the mean trend, with a warning | Local regression. In 1 of 40 random splits of real data this changed calls: 2 at 0.05 instead of 5 ([details](../reference/null-real/report-2026-12-23.md#dexseq-on-the-same-splits)) |
| `one-sample-group` | Refused; each group needs two samples | Accepted |
| `odds-ratio` | An extra column, the log2 odds of this exon against the others | Not given |
| `converged-fold` | Exon fold changes from fits run to their optimum | Fits stop early (`tol = 0.01`), up to 0.035 log2 units away in our data |
| `infinite-fold` | An exon without reads in one group has an infinite fold change and no weight in the level of its gene | A number that depends on where the fit stopped, 1.2 to 23 in size on Pasilla and mostly above 7. It shifts the other exons of the gene |
| `lone-exon` | No fold change or usage for an exon that is the only one of its gene with reads in every group. It could only be compared with itself, which always gives 0. Genes under the large-gene model are not affected | A number that depends on where the fits stopped. It goes to 0 with converged fits |
| `silent-gene` | No fold change against a group in which the whole gene has no reads | A number without meaning |
| `count-file-order` | Count files in another order are an error | The check never fails, so counts can be mixed up |
| `gene-name-order` | Names of joined genes and transcripts are sorted | An order that changes from run to run |
| `match-by-name` | Sample labels must agree and are matched | Sample table is used in the order given |
| `sorted-samples` | Samples are ordered by name inside, so column order never matters | R's own order; rounding can change a few dispersions |
| `scaled-covariates` | Numeric covariates are centered and divided by their standard deviation | Used as given; DESeq2 advises users to scale them |
| `fallback-optimizer` | SciPy's L-BFGS-B. It can stop at another point than R's | R's `optim`, with the same objective, step and start |
| `fit-check` | A fit that ends short of its optimum, or gives a clearly negative statistic, is marked `fit_not_converged` | Reported as R's `optim` states it |
| `stored-simulation` | DESeq2's simulated histograms for small designs are stored with the package | Simulated again in each run, with a fixed seed |
| `cooks-filter` | None | Present, but never acted in the standard designs we checked |

`scaled-covariates` leaves the model unchanged, but not the outcome of the fitting. With
ages from 58 to 64 as given, DEXSeq makes 43 calls at 0.1 on the synthetic `narrow-age`
set. For one of them, g030:E007 with a mean count of 2, the p-value is 2e-15, against
0.02 after `scale()`. With `scale()` DEXSeq makes the same 42 calls as Exonara. In other
simulated data DEXSeq stopped with an error once 2018 or 100,000 had been added to a
covariate. With a covariate in very small units (ages times 1e-6) its ridge penalty
removed nearly the whole slope, and 1 call at 0.1 and 5 at 0.05 were missing. The checks
other than `narrow-age` were exploratory.

These entries of 0.1.0rc2 are closed: `mean-trend`, `small-design-prior`, `zero-group`,
`low-fitted-mean`, `failed-fit`, `zero-gene-sample`, `no-filtering`, `optimizer` and
`negative-statistic`.

## Real differences without an explanation in R's noise

### Current core

All ten data sets of the [protocol of the current core](core-protocol.md) pass it, as do the four
[later real ones](#later-real-data). The
Pasilla comparison below now passes its own limits. **One limit of the protocol fails**: the
one for bins that need the second optimizer. None of the ten data sets has such a bin, so
they could not test it. On the [test data made for this
case](../reference/core/fallback.R), 12 of 63 bins are outside. None of the 12 is settled in
both tools; all 48 bins that are settled in both pass. Against DESeq2 1.54.2, which starts this
optimizer elsewhere, 16 are outside, and 2 of the 46 settled ones
([details](../reference/bioc-3.24/report-2026-12-23.md)).

These differences remain:

| Data | Exonara against R | R against reordered R |
| --- | --- | --- |
| Full Pasilla, raw dispersions | 19 of 52,319 outside; the largest is 9.1e-6 against 1e-8 | Not run at full size |
| Full Pasilla, mean trend, final dispersions | 1,302 outside; one differs 30-fold (0.20 against 6.19), the others by at most 0.6% | Not run at full size |
| Eight synthetic sets of 429 to 834 bins | 0 to 3 raw dispersions outside | 1 to 7 outside in the worst of 20 orderings |
| `numeric` set, which R got without scaling | Largest change of a final dispersion 0.04847% | 0.04842% |
| Nine failing simulated seeds of 72 bins | 69 to 71 outside, by at most 0.059 | 69 to 71 outside in the worst ordering, by at most 0.059 |
| 63 bins with the second optimizer | 12 statistics outside, by up to 3.9 | Not run |
| HNRNPC, three tables of chromosome 14 | 0 to 2 raw dispersions outside, by at most 0.09%. Inside the limit, ratios up to 3.8 between values below 1e-7, which are practically zero | `hnrnpc` only: at most 4 outside. **No ratio above 1.005 in any ordering, against 2.2 here** |
| Parathyroid, 418,621 bins | 21 raw dispersions outside: 19 by at most 5%, and 2 about 530-fold and 1,200-fold, because Exonara ends at the lower bound of 1e-8 and DEXSeq near 1e-5. 18 final ones, by at most 0.16% | Not run at this size |

The [known limitations](support-matrix.md#current-code) explain them. No call at FDR 0.1
or 0.05 changed.

**The calls on the 2 against 2 set are not stable, in R either.** In 2 of the 20 orderings
DEXSeq itself changed 5 of its exon calls and 48 missing adjusted p-values, and one gene
q-value by 0.9. The equal counts of 65 calls are therefore partly luck. On the other seven
sets no call of DEXSeq changed in any ordering.

In an exploratory check we replaced raw dispersions whose value depends on rounding by the
other possible value. A single bin was enough to change one call at 0.1 on the three-group
set (g061:E001, which also changes 10 missing adjusted p-values) and one on the 2 against 3
set (g038:E001). The other five sets kept every call. The tests of the three unstable sets
start from R's raw dispersions.

### Fold changes

The [protocol](output-protocol.md) compares exon fold changes with DEXSeq as released, and
with DEXSeq's own code run to convergence. **Against the converged code every data set
passes in genes with reads in every tested bin and group**: no fold change differs by more
than 5e-7, on nine synthetic runs and 35,211 of the 52,319 tested bins of Pasilla. For bins
next to an exon without reads, the limit passes in all but one run.

These limits fail ([report](../reference/fold_changes/report.md)):

- **At most 1% of the fold changes differ from DEXSeq as released by more than 0.001.** Pasilla
  has 1.8% (622 bins, at most 0.015), `sparse` 3.7% (19, at most 0.016) and `two-group` 1.1%
  (6, at most 0.002) and 1.2% with the second model. The whole run from counts fails for the
  same reason on Pasilla and `two-group`. The
  cause is DEXSeq's early stop: for every one of these bins the distance is no larger than
  the distance from DEXSeq to its own converged fit.
- **An exon without reads in one group is infinite with DEXSeq's sign.** 429 of 5,471 such bins
  on Pasilla and 10 of 111 in `sparse` are missing instead. All of them are in genes
  without any read in that group, where nothing is known about usage. The protocol had
  not foreseen this case.
- **The same bins are missing.** This fails on Pasilla, `sparse`, `two-group`, `blocked` by
  condition and `three-group`. R gives a number for every tested bin. On Pasilla 1,061 fold
  changes are missing only here: the 429 above and 632 of `lone-exon`. The usage is missing
  for 1,104 and 1,167 bins, because it is also unknown in genes where every bin lacks reads in
  some group. On the synthetic sets 1 to 21 bins are missing. No bin is missing for
  another reason. The first version of the report judged this limit only for genes without
  empty bins and showed it as passed. It also gave the `lone-exon` bins a fold change of 0,
  which a review found misleading.
- **One bin with the second model for every gene.** In `two-group` one bin is the only one of
  its gene with reads after treatment. Its fold change is infinite here and arbitrary in R.

The effect of these choices can be seen on Pasilla. Of the 52,319 tested bins, 17,108 are in genes
with a bin that has no reads in one group:

| Bins | Exonara | DEXSeq as released |
| ---: | --- | --- |
| 5,042 without reads in one group, in a gene that has some | Infinite | 1.2 to 23 in size, 250 of them below 7 |
| 429 without reads in one group, like their whole gene | Missing | A number without meaning |
| 632 that are the only ones of their gene with reads in every group | Missing | Up to 4.6 in size, 503 above 0.1 |
| 11,005 others | A number | Up to 1.3 away; 678 differ by more than 0.1, and 180 have another sign |

In the last row Exonara agrees with DEXSeq's converged code when the empty bins are left out.

### Later real data

The [protocol](real-data-protocol.md) covers HNRNPC knockdown (human, chromosome 14, from BAM files) and
parathyroid cultures (human, whole genome, patient as covariate). **The test passes every limit
and every call agrees** ([report](../reference/real/report-2026-12-23.md)). For fold changes the limits
that failed on Pasilla fail again for the same reasons: DEXSeq's early stop (2.3% of the parathyroid bins
instead of 1%, at most 0.035), `silent-gene` and `lone-exon`. Two failures are new:

- **Within 1e-6 of DEXSeq's converged fits.** 1 bin of HNRNPC with its files as samples and 5 of
  parathyroid miss this, by at most 2.0e-6. They have 2 or 3 reads in all. The exact solution can
  be [computed](../reference/real/exact.py) for them. Exonara has it, and R's fit stops slightly before it.
- **The same bins are missing.** DEXSeq's own fit fails for the 5 bins of one parathyroid gene, PTH,
  with up to 289,009 reads in a bin. Exonara gives numbers there.

### 0.1.0rc2

These two results failed their limits. Reordering samples in DEXSeq 1.58.0 did
not produce differences of this size, so they are **real differences, not R
noise**, and they remain unexplained under these rules. No call at FDR 0.05 changed.

"Outside" means a final dispersion that differs by more than 1e-6 plus
1e-4 relative.

| Data | Exonara against R | R against reordered R |
| --- | --- | --- |
| Pasilla, 25,353 bins, prior variance 0.25 | 5 outside, at most 2.6e-5 absolute and 2.1e-3 relative | 0, 0, 1, 0, 0 and 0 outside in six reorderings, at most 5.9e-6 absolute and 6.4e-4 relative |
| Simulated seed 86101, 72 bins | 71 outside, at most 1.1e-4 absolute | 0 outside in all eight orderings, at most 1.1e-7 absolute. **Wrong, see the correction below** |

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
