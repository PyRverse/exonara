# Supported behavior

This page describes 0.2.0rc1. The older 0.1.0rc2 has only a part
of it; the [changelog](../CHANGELOG.md) lists the differences.

| Area | Support and limits |
| --- | --- |
| Inputs | Prepared exon/bin × sample integer DataFrame; unique identifiers; finite counts ≤2³¹−1 |
| Gene map | One gene per counting bin; all rows required; no ambiguity resolution |
| Condition | Numbers 0/1, or text or categories with two or more groups; ≥2 independent biological replicates per group |
| Covariates | Sample table of numeric or grouping variables, each with its own effect on every exon; no interactions between them. Numeric variables are centered and divided by their standard deviation |
| Model | `~ sample + exon + covariate:exon + condition:exon` versus the same without `condition:exon`; NB LRT with one degree of freedom per group beyond the first |
| Rejected designs | A variable that is constant, or cannot be separated from the condition or an earlier covariate, and designs without residual degrees of freedom. The error names the variable |
| Normalization | Upstream default ratio estimator over exons positive in every sample; or user-supplied positive factors |
| Raw dispersion | Cox–Reid adjustment; alternating fitted means/dispersion, up to 10 iterations; upstream Armijo search and grid fallback |
| Trend | `fit_type="parametric"` (default) or `"mean"`, a 0.1% trimmed mean. If the parametric trend fails, a warning is given and the mean is used. No local regression |
| Shrinkage | Log-normal MAP prior; minimum variance 0.25; variance estimated from MAD and trigamma for residual df ≥4 and by DESeq2's simulation match for 1 to 3; high-dispersion outliers retained |
| Supplied dispersion range | Finite values from 1e-8 through max(10, 2 × number of samples), inclusive; larger values are rejected before fitting |
| Fitting | Fisher scoring with DESeq2's small ridge penalty; bins that do not converge go to a second optimizer (L-BFGS-B), whose result is checked |
| Adjustment | Independent filtering on the mean count, tuned for `alpha`, then BH. No Cook's filter and no stage-wise FDR |
| Genes | `gene_qvalues`, as DEXSeq's `perGeneQValue` |
| Effect | `log2_fold_change`, DEXSeq's exon fold change by group; and `log2_usage_odds_ratio`, the change in this/other exon log₂ odds, a different quantity |
| Fold changes | `estimate_fold_changes`: usage per group and fold changes for the condition or any other grouping, against any group. As in DEXSeq, covariates do not enter this fit, and genes with `2400 / samples` bins or more use a simpler model unless `max_rows=None`. No numeric variables |
| Annotation | `flatten_annotation`: Ensembl or GENCODE GTF to DEXSeq's bins, joining overlapping genes or dropping shared bins. No GFF3. A gene on two chromosomes or strands is an error |
| Count files | `read_htseq` for `dexseq_count.py`, `read_featurecounts` for exon-level tables. No counting from BAM/CRAM and no transcript quantification |
| Figure | `plot_deu`: fitted expression, usage or normalized counts per bin, gene model and transcripts. Needs matplotlib |

Library-size effects are offsets, while sample coefficients absorb gene-level changes.
Counts of other exons are summed within each gene, excluding the tested exon. The same
gene can therefore generate correlated tests. For gene-level error control use
`gene_qvalues`, not the exon-level adjusted values.

Bins are fitted in batches of 4,096, which limits the working memory of the fits. The rest
grows with the size of the count table and is a few times as large. The batch size does
not affect the results.

**The zero and unit of a numeric covariate do not matter.** Years such as 2018 to 2023 can
be used as they are. DEXSeq uses the numbers as given. It then stops with an error or can
report false changes, unless you call `scale()` yourself as DESeq2 advises. See
`scaled-covariates` in [the list of differences](acceptance.md#differences-on-purpose).

## Status of tested bins

Every bin with reads, in a gene whose other bins also have reads, is tested, as in
DEXSeq. `status` marks results that need care. If several apply, the lowest one in this
table is shown. Check `result.diagnostics["status_counts"]` after every run.

| Status | Meaning |
| --- | --- |
| `zero_exon_or_others` | **Not tested.** The bin, or the rest of its gene, has no reads in any sample |
| `ok` | Tested, nothing to report |
| `low_fitted_mean` | Some fitted mean is below 0.5. DESeq2 holds it at 0.5 while fitting |
| `zero_gene_sample` | The gene has no reads in at least one sample. That sample adds no information |
| `zero_group` | The bin, or the rest of its gene, has no reads in one of the groups |
| `fit_not_converged` | A fit stopped before its optimum, or gave a clearly negative statistic, which a good fit cannot. Do not rely on the result |
| `nonfinite_likelihood` | No statistic could be computed; the result is missing |

**`zero_group` is what a complete isoform switch looks like**, and it can be the
strongest change in the data. Read it with these limits in mind:

- **The size of the effect is not known.** `log2_fold_change` is infinite for the bin
  without reads. `log2_usage_odds_ratio` is then set by when the fitting stops, not by the
  data. Use only its sign, and look at the counts.
- **The other bin of a switch can have no fold change.** If it is the only bin of its gene
  with reads in every group, nothing is left to compare it with, and `log2_fold_change` is
  missing, even with a very small p-value. It is also missing if the whole gene has no
  reads in one of the two groups.
- **The p-value is approximate.** The χ² distribution assumes expected counts that are
  not near zero. DEXSeq makes the same approximation.
- **Holding low means at 0.5 can change the statistic a lot**, in DEXSeq too. In the gene HNRNPC
  after its knockdown, one bin gets 3.1 where a [direct fit](../reference/real/exact.py) gives 0.06, and
  another gets -0.55 and a p-value of 1 where it gives 0.85 and 0.36.
- **With few reads it often happens by chance.** Zeros in all three samples of a group
  are common when the expected count is about one. Check that the other group has
  consistent reads in every sample.

Bins with low counts also take part in the dispersion trend, as in DEXSeq. If your table
has many nearly empty rows, remove whole genes with few reads before the test. Removing
single bins changes the counts of the others in the gene.

### Transcript counts compared with DEXSeq

These numbers come from exploratory checks against DEXSeq 1.58.0 with the mean trend and
no filtering, on 2026-12-22 (0.1.0rc2) and 2026-12-23 (current core). Their scripts are
not in this repository. The data are human transcript counts from GeuvadisTranscriptExpr
(chromosome 19), with transcripts used as bins and BH at 0.05. "Swapped" means that the
two main transcripts were exchanged in 10% of genes in one group. The genotype was
picked for its strong association in the same data, so its calls are not evidence of an
effect.

| Comparison | Rows | No result in 0.1.0rc2 | Calls, 0.1.0rc2 / current / DEXSeq | Dispersions outside, current | Largest p-value difference, current |
| --- | ---: | ---: | ---: | ---: | ---: |
| Sex, 3 against 3 | 1,986 | 266 (13%) | 3 / 20 / 20 | 4 | 2.5e-4 |
| Sex, 3 against 3, light count filter | 3,441 | 1,523 (44%) | 0 / 19 / 19 | 6 | 6.8e-4 |
| Swapped, 3 against 3 | 1,986 | 266 (13%) | 31 / 52 / 52 | 1 | 1.7e-4 |
| Genotype, 10 against 10 | 1,785 | 100 (6%) | 3 / 7 / 7 | 3 | 3.6e-4 |
| Genotype, 10 against 10, 250 genes | 805 | 45 (6%) | 2 / 2 / 2 | 0 | 7.8e-4 |
| Sex, 10 against 10, 250 genes | 804 | 46 (6%) | 0 / 0 / 0 | 1 | 3.4e-3 |
| Swapped, 10 against 10, 250 genes | 804 | 46 (6%) | 24 / 24 / 24 | 2 | 8.1e-4 |

The current core tests every row and makes DEXSeq's calls in all seven comparisons.
"Outside" means a final dispersion that differs by more than 1e-6 plus 1e-4 relative; the
largest difference was 0.13%. **More calls are not more truth**: in the swapped 3 against
3 data 28 of DEXSeq's 52 calls were in swapped genes, against 26 of 31 for 0.1.0rc2.

## Small studies

Why this happens, and what was tried, is in the
[study of causes](../reference/null-cause/report-2026-12-24.md). In short: each bin's dispersion
is estimated from a few samples and used as if known, and the more bins are tested, the more
splits get a false call. Do not add factors estimated from the same samples as covariates;
they made it worse. Known batch variables help.

**With five samples per group or fewer, do not read an adjusted p-value below 0.05 as a 5%
false discovery rate.** We tested the current code on 500 simulated data sets of each
size, with 600 bins and no change in exon usage. At most 5% of them should have a
false call at 0.05:

| Samples | Data sets with a false exon call | With a false gene (q < 0.05) | DEXSeq, first 50 sets | Exonara, the same 50 |
| --- | ---: | ---: | ---: | ---: |
| 2 against 2 | **30.4%** | 30.2% | 32% | 34% |
| 3 against 3 | **30.0%** | 30.0% | 32% | 32% |
| 5 against 5 | **23.4%** | 23.4% | 22% | 22% |

These are DEXSeq's defaults. With the mean trend and no filtering it was 32%, 25% and 21%.
At 0.1 it was 44%, 40% and 36% instead of 10%. Usually one to three bins were called, at most
10. The [report](../reference/null/report-2026-12-23.md) has the intervals and the
[protocol](null-protocol.md) the simulation. We have not tested more than 5 samples per
group. Treat calls from small studies as candidates to confirm with other data.

**Real data are worse.** We drew 100 random splits of each size from 76 samples of normal human skin
and tested 1,000 genes (24,026 bins). Every call is false:

| Samples | Splits with a false exon call at 0.05 | At 0.1 | False calls: median, mean, most |
| --- | ---: | ---: | ---: |
| 3 against 3 | **83%** | 87% | 4, 55, 938 |
| 5 against 5 | **57%** | 65% | 1, 20, 599 |

With all 9,591 usable genes, 10 of 10 splits of 3 against 3 and 9 of 10 of 5 against 5 had false calls
in Exonara, up to 4,436.

DEXSeq called the same bins in 39 of the 40 splits it tested. In the other one it used its local trend.
The [report](../reference/null-real/report-2026-12-23.md) also has what common remedies do:

- **A stricter level helps most.** With adjusted p-values below 0.001, 59% and 27% of the splits still
  have a false call, with 8 and 2 calls on average. Half of the calls on Pasilla are lost too.
- **A count filter, a twofold change, a gene step first and the mean trend without filtering** each
  leave 69% to 79% and 40% to 53%.
- **Put known batches, donors and quality measures in `covariates`.** Uneven groups had many more
  false calls. We have not measured how much this helps.

These are samples of different people. Cultures of one cell line vary less, and we have not
tested them this way.

An earlier pilot with 0.1.0rc2 (3 against 3, FDR 0.05) found the same:

| Data sets with at least one false call | Exonara 0.1.0rc2 | DEXSeq, defaults | DEXSeq, mean trend |
| --- | ---: | ---: | ---: |
| Simulated, 600 bins | 21 of 50 | 19 of 50 | 21 of 50 |
| Real human heart samples with random groups, 150 genes | 11 of 20 | 17 of 20 | 18 of 20 |

In the heart data the largest number of false calls was 67 for Exonara and 85 for DEXSeq.
It was a small pilot, with transcripts instead of exon bins and random groups of 24 shared
donors that may differ in age, sex or batch.

With two samples per group the calls themselves can be unstable. On our synthetic 2 against
2 data, DEXSeq's own result changed in 2 of 20 runs in which only the order of the samples
was different: 5 exon calls and 48 missing adjusted p-values changed, and one gene q-value
moved by 0.9. The filter threshold had jumped after a small change in one raw dispersion.
Exonara can jump in the same way. If a result matters, repeat it with
`independent_filtering=False`.

## Not supported

- DEXSeq's local dispersion trend and `glmGamPoi`;
- interactions between covariates, observation weights and arbitrary formulas;
- Cook's-distance filtering and stage-wise testing;
- fold changes along a numeric variable;
- read counting, `plotMA`, `plotDispEsts` and the HTML report.

## Known limitations

### Current code

**The raw dispersion search depends on rounding.** For a few bins, both tools take a
decision from a gain in likelihood that is smaller than its rounding error. They can then
end at different raw estimates. In a large table this moves single bins. In a very small
one, a single bin moves the trend and with it nearly every dispersion. With the same raw
dispersions, both tools give the same trend, prior and final dispersions.

- In the [48 simulated runs](../reference/simulation/README.md) of 72 bins, **9 still
  fail the dispersion limit**, as many as in 0.1.0rc2 but not the same ones: 86112,
  86207, 86209 and 86211 of the original seeds, and 86301, 86305, 86403, 86404 and 86405
  of the additional ones. 630 final dispersions are outside, against 565 before. The
  largest difference is 0.059 (0.080 before). No call or outlier flag differs. **R itself
  misses the same limit on all nine seeds** when its samples are
  [reordered](../reference/simulation/reordered.csv), by as much as Exonara does.
- On the full Pasilla table 19 of 52,319 raw dispersions are outside the same limit, and
  21 with the library type as covariate. This moves the trend by about 1e-6
  relative and the prior variance by 1.3e-4, which puts 1,194 final dispersions just
  outside. Six differ by more than 0.1%. All tested bins and all calls at 0.1 and 0.05 agree.
- **A few bins have no stable shrunken dispersion.** With the mean trend, bin
  FBgn0033408:E002 of Pasilla (mean count 0.16) ends at 0.20 here and at 6.19 in DEXSeq,
  with p-values of 0.59 and 0.80. From R's own raw dispersions Exonara gets R's value, so
  a relative change of 3e-5 in the trend is enough to switch between the two.
- **Second optimizer.** Bins whose usual fit does not converge go to an optimizer that
  R and SciPy stop at different points. On test data made for this case the
  [limit written beforehand](core-protocol.md) **fails for 12 of 63 bins**, with a
  difference of up to 3.9 in the statistic. None of the 12 counts as settled in both tools:
  the other bins, 48 of them settled, are within the limit. Such bins are
  rare in real data: none in Pasilla. In the transcript data above 3% to 9% of the bins
  needed the second optimizer and all of them settled.

### 0.1.0rc2

The two sections below describe the scalar code of 0.1.0rc2 and are kept unchanged. The
raw dispersion search follows the same rules now, so its first limitation still applies.
That code is kept in `tests/scalar_model.py` to check the current one.

#### Estimated dispersions near flat raw-dispersion objectives (#10)

Estimated final dispersions can differ from DEXSeq 1.58.0 and DESeq2 1.52.0
by more than the 1e-6 absolute plus 1e-4 relative budget. In the
[dispersion stress study](../reference/simulation/README.md), 6 of 24
original seeds failed this gate with 424 bins outside it. The maximum
absolute raw and final difference was 0.08043 and the maximum trend
difference was 0.00112. Seeds 86101, 86106, 86112, 86207, 86209 and 86210
failed. With 24 additional seeds (86301–86312 and 86401–86412), 3 failed
with 141 bins outside and a maximum final difference of 0.000304. No BH
decision at 0.05, outlier flag or fit validity changed in any of these
48 runs.

The differences start in the raw dispersion search. When the Armijo line
search stops after one iteration, both implementations replace its result
with the grid estimate. Near a flat Cox–Reid objective the first-step gain
is at round-off scale, so the two implementations can take opposite
accept or reject decisions on the first proposal. One then stops after one
iteration and uses the grid estimate while the other continues the line
search. One raw estimate also moves the shared mean trend and therefore
every MAP estimate in that run. Replaying the same proposal with R's inputs
at 40 and 70 significant digits accepted only 86112 e67 of four traced
cases. R took the opposite decision in three of the four.

Experimental ridge Fisher scoring for the alternating means reduced the
original failures to 3 seeds and 210 bins. On the additional seeds it
increased the bins outside from 141 to 212, with a maximum final
difference of 0.000856. It is not adopted and is not part of the runtime
or the wheel.

On 2026-12-17 the maintainer scoped this as a documented limitation with
no runtime change. The original gate and the failing reports
([results.csv](../reference/simulation/results.csv),
[holdout-newton.csv](../reference/simulation/holdout-newton.csv),
[fisher.csv](../reference/simulation/fisher.csv) and
[holdout-fisher.csv](../reference/simulation/holdout-fisher.csv)) are
retained unchanged. Do not assume that estimated dispersions agree with
DEXSeq within the budget; the differences above come from synthetic data
only. Supplied dispersions are not affected.

A [trace of every search](../reference/search/README.md) (#17) found that
opposite grid choices in 9 bins account for 564 of the 565 failed bins in the
48 runs. The choice depends on the curvature of the objective, which is near its
critical value at low residual df. DEXSeq used the grid for most converged
searches at residual df 2 and 3. On Pasilla the two largest failures come from
the limit that stops the raw alternation instead. The recommendation is to keep
the runtime unchanged.

The same choice can differ between platforms. On macOS arm64 the experimental
solver used the grid for seed 86210 e72 (2.23784), where Linux x86-64 and R kept
2.15741. The gain being tested was about 5e-13, below the rounding error (about 1e-11)
of the objective. The runtime uses the same rule, so estimated dispersions may not
be identical across platforms. The archived comparisons were run on Linux x86-64.

The [residual-df boundary regression](../reference/simulation/README.md#residual-df-boundary-regression)
shows the same mechanism. At residual df 3 (three versus two samples, seed
86501) one raw grid decision moves 70 of 72 final dispersions outside the
budget (maximum 9.25e-5) without changing BH calls or outlier flags. The
test keeps it as a non-strict expected failure.

#### Pasilla real data

The [Pasilla comparison](../reference/pasilla/report.md) with DEXSeq 1.58.0
and DESeq2 1.52.0 fails the frozen budgets of the
[protocol](pasilla-protocol.md) in both arms. The script exits 1.

In the fixed-dispersion arm one of 25,353 p-values is outside its budget.
For FBgn0013749:001 the LRT statistics are 1.7e-8 in Python and 7.7e-9 in
R, within the LRT budget. Near zero the χ² tail is steep, so p-values near
1 (0.999897 and 0.999930) differ by 3.3e-5. Neither tool reports a
discovery.

In the estimated arm, with supplied prior variance 0.25, five final
dispersions are outside the 1e-6 absolute plus 1e-4 relative budget
(maximum 2.6e-5 absolute and 0.0021 relative). One LRT statistic and one
p-value, both for FBgn0041171:005, are also outside. The trend differs by
1e-9. R used the raw-dispersion grid fallback for an inferred 301 bins and
Python for 299, and the two disagree on six bins. This is the search
behaviour described for the simulations under #10. Both tools report the
same 67 BH discoveries at 0.05 and no outlier flags, conditional on the
failed dispersion gate. All bins were valid in both tools.

On 2026-12-17 the maintainer scoped this as a documented limitation with
no runtime change. The budgets, the failing arms and the archived
[report.json](../reference/pasilla/report.json) are retained unchanged.
These are exon-level BH results; they make no gene-level claim.
