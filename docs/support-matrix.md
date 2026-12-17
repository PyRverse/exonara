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
