# Batched core against DEXSeq

Written by `reference/core/compare.py` with the limits in `docs/core-protocol.md`.
DEXSeq 1.58.0, DESeq2 1.52.0, R 4.6.1; Exonara 0.2.0rc1 (source 35138afb8f64), Python 3.11.18, NumPy 2.4.6, SciPy 1.17.1, pandas 3.1.2.

| Data | Result | Tested, Python / R | Calls at 0.1, Python / R / shared | Gene calls | CPU s, Python / R |
| --- | --- | ---: | ---: | ---: | ---: |
| hnrnpc | PASS | 13,107 / 13,107 | 1023 / 1023 / 1023 | 195 / 195 / 195 | 23.7 / 199.9 |
| hnrnpc-runs | PASS | 13,107 / 13,107 | 1602 / 1602 / 1602 | 222 / 222 / 222 | 22.1 / 242.7 |
| hnrnpc-featurecounts | PASS | 13,816 / 13,816 | 1143 / 1143 / 1143 | 210 / 210 / 210 | 22.0 / 125.8 |

## hnrnpc

| Largest difference from R | Raw outside | Raw, log | Final outside | Final, log | p | Adjusted p |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| default | 1 | 0.81 | 0 | 0.00048 | 3.2e-06 | 3.6e-06 |
| mean | 1 | 0.81 | 0 | 5.6e-05 | 9.9e-07 | 2.3e-06 |
| R reordered | 4 | 0.005 | 0 | 0.00048 | 3.2e-06 | 1e-05 |

Statuses: {'ok': 9835, 'zero_exon_or_others': 7761, 'zero_group': 1680, 'low_fitted_mean': 1494, 'zero_gene_sample': 96, 'fit_not_converged': 2}.
Fallback optimizer: no bins, so its limit is not judged.
DEXSeq's calls stay the same in all 20 reordered runs.
Larger than in 20 reordered R runs: raw_log_ratio.

## hnrnpc-runs

| Largest difference from R | Raw outside | Raw, log | Final outside | Final, log | p | Adjusted p |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| default | 0 | 0.00093 | 0 | 0.00048 | 8.1e-06 | 2.4e-05 |
| mean | 0 | 0.00093 | 0 | 1.5e-05 | 2.6e-06 | 5.8e-06 |

Statuses: {'ok': 9653, 'zero_exon_or_others': 7761, 'zero_group': 1681, 'low_fitted_mean': 1642, 'zero_gene_sample': 130, 'fit_not_converged': 1}.
Fallback optimizer: no bins, so its limit is not judged.

## hnrnpc-featurecounts

| Largest difference from R | Raw outside | Raw, log | Final outside | Final, log | p | Adjusted p |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| default | 2 | 1.3 | 0 | 0.0005 | 1.9e-05 | 2.7e-06 |
| mean | 2 | 1.3 | 0 | 2.1e-05 | 1.7e-06 | 1.4e-05 |

Statuses: {'ok': 10482, 'zero_exon_or_others': 7052, 'zero_group': 1699, 'low_fitted_mean': 1546, 'zero_gene_sample': 87, 'fit_not_converged': 2}.
Fallback optimizer: no bins, so its limit is not judged.

Peak memory of the whole comparison: 173 MB.
