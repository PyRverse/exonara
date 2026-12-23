# Supported behavior

| Area | Initial support and limits |
| --- | --- |
| Inputs | Prepared exon/bin × sample integer DataFrame; unique identifiers; finite counts ≤2³¹−1 |
| Gene map | One gene per counting bin; all rows required; no ambiguity resolution |
| Design | Numeric condition 0/1; independent biological replicates; ≥2 per group |
| Model | Full sample + exon + condition:exon versus reduced sample + exon; 1-df NB LRT |
| Normalization | Upstream default ratio estimator over exons positive in every sample; or user-supplied positive factors |
| Raw dispersion | Cox–Reid adjustment; alternating fitted means/dispersion, up to 10 iterations; upstream Armijo search and grid fallback |
| Trend | DEXSeq `fitType="mean"`, a 0.1% trimmed mean; no parametric/local trend |
| Shrinkage | Log-normal MAP prior; MAD/trigamma variance estimator for residual df ≥4; minimum variance 0.25; high-dispersion outliers retained |
| Smaller designs | Explicit prior variance or dispersions required; upstream low-df Monte Carlo prior estimator is not implemented |
| Testing | Supplied or estimated dispersions; same final dispersion in full/reduced GLMs; χ² tail with one degree of freedom |
| Supplied dispersion range | Finite values from 1e-8 through max(10, 2 × number of samples), inclusive; larger values are rejected before fitting |
| Adjustment | BH over finite exon p-values; no independent filtering, Cook's filter, gene-level aggregation, or stage-wise FDR |
| Effect | Change in this/other exon log₂ odds; not DEXSeq's alternative fold-change estimator |
| Zero exon / zero others | Missing test result with `zero_exon_or_others` status |
| Zero gene count in a sample | `zero_gene_sample`; excluded rather than silently regularized |
| Complete separation | `condition_boundary`; one condition has no this or no others counts; excluded, so [complete isoform switches are not reported](#bins-returned-as-missing) |
| Very small fitted means | Fits below 0.5 are excluded; boundary behavior is not claimed equivalent to upstream |
| Failed fit | Explicit failure status and missing statistic/p-value; nonfinite likelihoods or LRT statistics never produce valid p-values |
| Other designs | No covariates, paired-subject effects, >2 conditions, continuous predictors, or observation weights |
| Input preparation | No GTF flattening, BAM/CRAM counting, transcript quantification, or annotation download |

The [sparse reference](validation.md#sparse-boundaries) exercises the 0.5
fitted-mean floor after both fits. A nonconverged optimizer or nonfinite
likelihood excludes that bin. Other valid bins from the same gene can remain
in the BH family. The exclusions below the supported floor and for separation
can change the set of discoveries relative to DEXSeq.

Library-size effects are represented as offsets, while sample coefficients
absorb gene-level changes. Counts of other exons are summed within each gene,
excluding the tested exon. The same gene can therefore generate correlated tests;
the reported adjusted values follow the stated BH procedure, not a separate
gene-level error-control guarantee.

The GLM fitter uses an unpenalized, damped Newton optimizer with an observed
Hessian. DESeq2 uses a small coefficient ridge and Fisher scoring with fallback
optimization. This implementation difference produces small numerical differences
on the documented fixtures; it is not hidden by an exact-parity claim.
The [simulation study](../reference/simulation/README.md) evaluates ridge
Fisher scoring in a separate benchmark. This experimental solver has no
public API and is excluded from the wheel.

## Bins returned as missing

An exon or transcript with no reads in one group, or with a fitted mean below
0.5, gets no p-value. **A complete isoform switch is therefore not reported**,
even when it is the strongest change in the data. DEXSeq tests these bins. The
same applies to every bin of a gene with no reads in one sample.

No warning is raised. Check `result.diagnostics["status_counts"]`, and look at
the counts of the bins whose `status` is not `ok`.

These numbers come from exploratory checks against DEXSeq 1.58.0 on 2026-12-22.
Their scripts are not in this repository yet.

### Measured with the 0.1.0rc2 code

Human transcript counts from GeuvadisTranscriptExpr (chromosome 19), transcripts
used as bins, BH at 0.05. DEXSeq used the mean trend without filtering and
tested every row. "Swapped" means that we exchanged the two main transcripts in
10% of genes in one group. The genotype was picked for its strong association
in the same data, so its calls are not evidence of an effect.

| Comparison | Rows | No Exonara result | Calls, Exonara / DEXSeq | DEXSeq calls on rows without a result |
| --- | ---: | ---: | ---: | ---: |
| Sex, 3 against 3 | 1,986 | 266 (13%) | 3 / 20 | 15 |
| Sex, 3 against 3, light count filter | 3,441 | 1,523 (44%) | 0 / 19 | 18 |
| Swapped, 3 against 3 | 1,986 | 266 (13%) | 31 / 52 | 19 |
| Genotype, 10 against 10 | 1,785 | 100 (6%) | 3 / 7 | 3 |
| Genotype, 10 against 10, 250 genes | 805 | 45 (6%) | 2 / 2 | 0 |
| Sex, 10 against 10, 250 genes | 804 | 46 (6%) | 0 / 0 | 0 |
| Swapped, 10 against 10, 250 genes | 804 | 46 (6%) | 24 / 24 | 0 |

Exonara made no call that DEXSeq did not make. The extra DEXSeq calls are not all
true: in the swapped 3 against 3 data, 28 of its 52 calls were in swapped genes,
against 26 of 31 for Exonara.

**The bins that do get a result also differ from DEXSeq.** Bins with no reads in
one group, and genes with no reads in one sample, are left out before the shared
dispersion trend is computed. This moves the trend, and with it the dispersion and
p-value of the other bins. Bins with low fitted means do count towards the trend,
but their first dispersion estimates can differ from DEXSeq's, which moves it again.
With the light filter, leaving the bins out of DEXSeq's own estimates lowers the
trend from 2.192 to 1.499, and Exonara's first estimates bring it to 1.542.

The table covers only bins with status `ok` and compares them with DEXSeq's mean
trend. "Outside" means a final dispersion that differs by more than 1e-6 plus 1e-4
relative.

| Comparison | Trend, Exonara / DEXSeq | Dispersions outside | Largest dispersion difference | Largest p-value difference |
| --- | ---: | ---: | ---: | ---: |
| Sex, 3 against 3 | 1.271 / 1.275 | 1,664 of 1,720 | 1.8% | 0.0037 |
| Sex, 3 against 3, light count filter | 1.542 / 2.192 | 1,918 of 1,918 | 41% | 0.12 |
| Swapped, 3 against 3 | 1.269 / 1.275 | 1,625 of 1,720 | 1.3% | 0.0021 |
| Genotype, 10 against 10 | 1.121 / 1.150 | 1,616 of 1,685 | 1.0% | 0.0018 |
| Genotype, 10 against 10, 250 genes | 1.132 / 1.149 | 733 of 760 | 2.6% | 0.0038 |
| Sex, 10 against 10, 250 genes | 1.189 / 1.208 | 734 of 758 | 1.3% | 0.0025 |
| Swapped, 10 against 10, 250 genes | 1.188 / 1.207 | 758 of 758 | 1.2% | 0.0027 |

With the light filter, half of the dispersions differ by more than 9%. Adjusted
p-values also change because fewer bins enter the BH adjustment.

One transcript had 554, 1,532 and 283 reads in one group and none in the other.
DEXSeq gave p = 8e-13 and Exonara no result. In the Pasilla data, DEXSeq's 2nd,
3rd and 8th strongest bins also got no result from Exonara. The 2nd has 712, 932
and 1,184 reads against 0, 1, 0 and 0.

### Estimated by applying Exonara's rules in R

Exonara itself has not been run on the full, unfiltered Pasilla table (70,463
bins, 7 samples). An emulation of its rules in R gave no result for 12,202 of the
52,319 bins that DEXSeq tests (23%). At FDR 0.1 the emulation called 196 bins and
DEXSeq with its defaults 233, including all 196. Of the 37 missed bins, 16 had no
result. The other 21 fell short because of the different trend, shrinkage and
filtering. On a 498-bin example the emulation agreed with Exonara on every status
and all 13 calls.

The archived [Pasilla comparison](#pasilla-real-data) does not show this problem.
It keeps only bins with at least ten reads in every library.

## Small studies

**With about three samples per group or fewer, do not read an adjusted p-value
below 0.05 as a 5% false discovery rate.** In a pilot with no real differences,
both DEXSeq and Exonara 0.1.0rc2 made false calls far more often than in 5% of
data sets, 3 against 3 samples, FDR 0.05:

| Data sets with at least one false call | Exonara | DEXSeq, defaults | DEXSeq, mean trend |
| --- | ---: | ---: | ---: |
| Simulated, 600 bins | 21 of 50 | 19 of 50 | 21 of 50 |
| Real human heart samples with random groups, 150 genes | 11 of 20 | 17 of 20 | 18 of 20 |

In the simulation this was usually a few bins: 0.8 false calls on average and at
most 5 for Exonara. In the heart data the largest number was 67 for Exonara and 85
for DEXSeq. Exonara made fewer calls there because it skips bins, not because it
controls errors better.

This was a pilot, not a validation. It had few and small data sets, transcripts
instead of exon bins in the heart data, and random groups of 24 shared donors that
may differ in age, sex or batch. It did not test fewer than three samples per
group, where there is even less information. Treat calls from small studies as
candidates to confirm with other data.

## Outside the 0.1.0rc2 scope

The release candidate covers only the rows above. These are not supported
and are not claimed:

- DEXSeq's default parametric or local dispersion trends and the low-df
  Monte Carlo prior-variance estimator;
- covariates, paired samples, more than two conditions, continuous
  predictors, observation weights or arbitrary design formulas;
- independent filtering, Cook's-distance filtering, gene-level q-values
  (`perGeneQValue`) or any gene-level error control;
- DEXSeq's `estimateExonFoldChanges` effect sizes;
- inference for complete separation, zero gene counts or fitted means
  below 0.5, which are reported as excluded statuses;
- the experimental ridge Fisher solver in reference/simulation/fisher.py; and
- GTF flattening, read counting and annotation handling.

## Known limitations

### Estimated dispersions near flat raw-dispersion objectives (#10)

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

### Pasilla real data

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
