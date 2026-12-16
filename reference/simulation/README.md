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
python reference/simulation/compare.py "$work" "$work/results.csv"
```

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

The last null bin alternates 10 and 4,000 counts to stress outlier
retention. It is a deterministic stressor outside the NB model. The
library gradient is aligned with group. Limited replication, the prior
choice and a single trend restrict interpretation of the observed rates.
