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
