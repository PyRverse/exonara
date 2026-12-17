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
| Complete separation | `condition_boundary`; one condition has no this or no others counts; excluded |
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
