# Dispersion stress study

R 4.6.1 seeds 86101–86112 for four samples and 86201–86212 for six.
Balance conditions, use library multipliers from 0.65 to 1.35, 24 genes
with three independent NB bins each and dispersions 0.05, 0.15 and 0.3.
Shift the first bin fivefold in four genes (all three usage fractions
change), double expression alone in four others and add one variable
null bin. Compare median ratio factors, mean trend and MAP with explicit
prior variance 0.25 at two residual df and estimated variance at four.
Record raw, trend and final errors, outlier disagreements and invalid fits.
Use 1e-6 absolute plus 1e-4 relative for final dispersion and exact BH
calls at 0.05. Report replicate FDP and power with Monte Carlo SE
(sample SD divided by square root of completed replicates). Zero calls
give zero FDP. Target SE ≤0.1. Keep failures without replacement.

`DEXSeq::estimateDispersions` has no argument for a supplied prior
variance. For four samples the generator therefore calls DESeq2's
`estimateDispersionsGeneEst`, `estimateDispersionsFit` and
`estimateDispersionsMAP` directly on the DEXSeq object. That path skips
the wrapper's recomputation of exon-only `baseMean` and `allZero` before
the trend fit and its final `pmin(dispersion, ncol(object))` cap, which is
8 here. DESeq2 MAP still caps at 10. Exonara caps at twice the sample
count, which is also 8. With the mean trend `baseMean` does not change
the fitted value. No simulated bin has zero exon or other counts, and the
largest R final dispersion in the archived four-sample runs is 2.91, so
these omissions did not affect the reported results. The six-sample arm
uses the DEXSeq wrapper.

Run from the repository root with the pinned packages and a new directory.

```sh
work=$(mktemp -d)
Rscript --vanilla reference/simulation/generate.R "$work"
PYTHONPATH=tests python reference/simulation/compare.py "$work" "$work/results.csv"
PYTHONPATH=tests python reference/simulation/compare.py "$work" "$work/fisher.csv" --fisher
```

These commands run the scalar code of 0.1.0rc2, kept in `tests/scalar_model.py`. Add
`--core` to run the current package. Its results are in
[results-2026-12-23.csv](results-2026-12-23.csv) and
[holdout-2026-12-23.csv](holdout-2026-12-23.csv), and
[reorder.R](reorder.R) shows how much R itself moves on the failing seeds
([reordered.csv](reordered.csv)).

Compare the output with [the archived runs](results.csv). The comparison
exits 1 for a failed gate or rejected run. Use
`python -m pytest -q tests/test_simulation.py` for the small CI check.

## Results against DEXSeq 1.58.0 and DESeq2 1.52.0

| Samples | Failed comparisons | Mean FDP ± MCSE | Power ± MCSE |
| --- | ---: | ---: | ---: |
| 4 | 3 of 12 | 0.0417 ± 0.0417 | 0.1667 ± 0.0624 |
| 6 | 3 of 12 | 0.0104 ± 0.0104 | 0.4306 ± 0.0490 |

All 1,728 bins had finite adjusted values and Python reported successful
fits. R emitted warnings including conversion of design variables to
factors. Finite results alone do not establish optimizer convergence.
All outlier flags and BH decisions agreed and both precision targets
passed. **424 final dispersions failed tolerance**. Maximum absolute
raw and final differences reached 0.08043 and mean trend error reached
0.00112. Size factor errors were below 6e-15. See #10 for investigation.
The failure is recorded as a
[known limitation](../../docs/support-matrix.md#known-limitations).

The last null bin alternates 10 and 4,000 counts to stress outlier
retention. It is a deterministic stressor outside the NB model. The
library gradient is aligned with group. Limited replication, the prior
choice and a single trend restrict interpretation of the observed rates.

## Follow-up on #10

The default runtime and the original results above use Newton fits for alternating means. Using
DESeq2-style ridge Fisher scoring in the same coefficient basis as DEXSeq
reproduced the raw estimates for 86101 e71 and 86210 e72. To reconstruct
[the regression cases](trace.json), use the generator's counts, sums of
the other two bins, first n size factors and raw estimates. Extract the
corresponding rows of `assays(d)[["mu"]]` after dispersion estimation.

The repeat passed 21/24 seeds. The remaining 210 final dispersion
differences spread through the shared trend from four raw fits. Outlier
flags and BH calls agreed. The final alternating means for these four
matched R within 3e-11 absolute. The last dispersion search differed.

| Seed | Bin | Python iterations | R iterations | Python first step log objective gain |
| --- | --- | ---: | ---: | ---: |
| 86106 | e71 | 23 | 1 | -2.47e-12 |
| 86112 | e67 | 1 | 4 | 6.54e-13 |
| 86209 | e01 | 1 | 2 | 6.25e-13 |
| 86209 | e26 | 4 | 1 | -5.54e-13 |

The Python columns come from [iterations.csv](iterations.csv). It uses
Fisher scoring for the alternating means and was produced on Linux x86-64
with NumPy's OpenBLAS and `OPENBLAS_NUM_THREADS=1` from the generator
output:

```sh
PYTHONPATH=tests python reference/simulation/iterations.py "$work" \
    reference/simulation/search.csv "$work/iterations.csv"
```

R iterations come from search.csv.
The gains are at round-off scale and depend on the platform. An earlier
unarchived run reported 3 iterations for 86209 e26 and gains of -2.53e-12,
5.47e-13, 3.69e-13 and -1.24e-12. Treat these values as illustrative. They
do not change the comparison results or the gates.

For these estimates a one-iteration search invokes the grid. Tiny changes
in objective evaluation can therefore move the estimate by a grid step.
The precise source of the differences needs independent review. The
original thresholds and grid policy remain in force.

### Replay the same proposal in R, Python and decimal arithmetic

Run from the repository root. The committed search.csv is sufficient for
the Python replay. To regenerate it, choose a new output file.

```sh
work=$(mktemp -d)
Rscript --vanilla reference/simulation/trace.R "$work/search.csv"
PYTHONPATH=tests python reference/simulation/replay.py "$work/search.csv"
```

The table below holds the R starting log dispersion, score, counts and
means fixed across implementations. It differs from the end-to-end trace
above, where each implementation fits its own means. The decimal check
uses a rising factorial for the gamma ratio and eliminates sample effects
from the information determinant. Both 40 and 70 digits give the same
gains when rounded to binary64.

| Seed and bin | R gain | Python gain | Decimal gain | Armijo minimum |
| --- | ---: | ---: | ---: | ---: |
| 86106 e71 | 1.82e-12 | -2.27e-12 | -7.04e-14 | 1.37e-16 |
| 86112 e67 | -4.55e-13 | 2.06e-13 | 4.23e-15 | 9.38e-19 |
| 86209 e01 | -1.82e-12 | 1.72e-12 | -3.26e-12 | 2.30e-14 |
| 86209 e26 | 0 | 1.14e-13 | -3.30e-13 | 3.05e-16 |

Only 86112 e67 meets the minimum at high precision. R accepted 86106 e71
and 86209 e26, including a tie after rounding. Python accepted the last
three proposals on these shared inputs. Reproducing the binary64 branch
is sensitive to the arithmetic used. This diagnostic leaves the original
acceptance criteria unchanged and does not establish which grid policy
should be used for inference.

### Independent seeds for the candidate solver

Repeat the original generator with a seed offset of 200 (86301–86312
and 86401–86412). The model, evaluation and tolerances are unchanged.
These inputs were generated after the solver change. They are additional
synthetic data from the same design.

```sh
work=$(mktemp -d)
Rscript --vanilla reference/simulation/generate.R "$work" --holdout
PYTHONPATH=tests python reference/simulation/compare.py "$work" "$work/results.csv" --holdout
PYTHONPATH=tests python reference/simulation/compare.py "$work" "$work/fisher.csv" --holdout --fisher
```

| Seeds | Alternating solver | Failed seeds | Bins outside | Max final error |
| --- | --- | ---: | ---: | ---: |
| Original | [Newton](results.csv) | 6 | 424 | 0.08043 |
| Original | [Ridge Fisher](fisher.csv) | 3 | 210 | 0.000106 |
| Additional | [Newton](holdout-newton.csv) | 3 | 141 | 0.000304 |
| Additional | [Ridge Fisher](holdout-fisher.csv) | 3 | 212 | 0.000856 |

The additional Newton failures are 86305, 86403 and 86407. The candidate
fixes 86407 but introduces 86303. Both report zero BH or outlier
disagreements and zero invalid fits. The original reduction in discrepancies
did not generalize. Keep this solver experimental pending independent review.

See [the search trace](../search/README.md) for the later investigation of
which decisions cause these failures.

## Residual-df boundary regression

Exonara estimates the prior variance from residual df 4 upward and needs
an explicit value below that. [boundary.R](boundary.R) fixes R seed 86501,
fixed before the first run, and simulates the same gene structure as the
study with six samples, three per group. Library multipliers 1.35, 0.6,
1.0 / 0.75, 1.5, 0.9 vary within each group instead of following condition.
The six-sample fit has residual df 4 and uses the DEXSeq wrapper and its
estimated prior variance. Dropping s6 leaves an unbalanced three versus two
design with residual df 3. It uses the supplied-prior DESeq2 sequence with
variance 0.25 in both tools. The archived outputs also record R's raw and
MAP iteration counts and GLM convergence flags.

```sh
work=$(mktemp -d)
Rscript --vanilla reference/simulation/boundary.R "$work/boundary"
python -m pytest -q tests/test_simulation.py
```

Compare the new files with [boundary-df4.csv](boundary-df4.csv),
[boundary-df3.csv](boundary-df3.csv) and the
[session information](boundary-session.txt).

| Residual df | Prior variance R / Python | Bins outside final budget | Max final error | Calls R / Python | Outlier flags |
| --- | ---: | ---: | ---: | ---: | ---: |
| 4 | 0.350512 / 0.350506 | 0 of 72 | 8.30e-6 | 4 / 4 | 2 / 2 |
| 3 | 0.25 supplied | 70 of 72 | 9.25e-5 | 3 / 3 | 1 / 1 |

All 72 bins in both designs were valid in Python and R reported converged
full and reduced fits. Size factors agreed within 2e-15. The residual df 3
design failed the original 1e-6 absolute plus 1e-4 relative dispersion
budget. One raw estimate, e19, differed by 0.00565. R ended that search
after one iteration and used the grid while Python's search took two
iterations. This is the mechanism of #10. The changed raw estimate moved the
shared trend by 7.9e-5 and with it 70 of 72 final dispersions. At residual
df 4, e25 had a raw difference of 0.00028 without a grid fallback in either
tool, and every final dispersion was within budget. The failing result is
kept as a non-strict expected failure in the test. BH calls, outlier flags
and the df 4 prior variance are checked without exception. One seed per
design is a regression check, not an estimate of error rates.

## Coverage of #4

| Criterion | Evidence |
| --- | --- |
| Null genes, usage changes, expression-only shifts, heterogeneous dispersions | [generate.R](generate.R) and [boundary.R](boundary.R): 12 planted bins, 4 expression-only genes, dispersions 0.05, 0.15 and 0.3 |
| Unbalanced libraries and outliers | Multipliers 0.65–1.35 aligned with group, multipliers mixed within groups in boundary.R, alternating 10 / 4,000 null bin |
| Residual-df threshold and explicit prior | 4 samples (df 2) and 3 versus 2 (df 3) with prior variance 0.25; 6 samples (df 4) estimated |
| Raw, trend and MAP estimates, outlier flags, convergence, rejections | [results.csv](results.csv) and the boundary outputs; R iteration counts and convergence flags in the boundary outputs |
| Undefined or nonestimable fits | `py_invalid`, `r_invalid` and `statuses` columns; zero in all runs |
| FDP and power with replicates and uncertainty | 12 replicates per design with Monte Carlo SE in the results table above |
| Deterministic regression at the most informative boundary | `test_residual_df_boundary_against_dexseq` and the residual df 3 expected failure |
| Supported settings | [support matrix](../../docs/support-matrix.md) |
