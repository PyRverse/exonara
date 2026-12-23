# Batched core against DEXSeq

Written by `reference/core/compare.py` with the limits in `docs/core-protocol.md`.
DEXSeq 1.58.0, DESeq2 1.52.0, R 4.6.1; Exonara 0.2.0.dev0 (source 2fe857e038e8), Python 3.11.18, NumPy 2.4.6, SciPy 1.17.1, pandas 3.1.2.

| Data | Result | Tested, Python / R | Calls at 0.1, Python / R / shared | Gene calls | CPU s, Python / R |
| --- | --- | ---: | ---: | ---: | ---: |
| pasilla | PASS | 52,319 / 52,319 | 233 / 233 / 233 | 157 / 157 / 157 | 30.6 / 294.3 |
| pasilla-library | PASS | 52,319 / 52,319 | 424 / 424 / 424 | 249 / 249 / 249 | 41.6 / 436.6 |

## pasilla

| Largest difference from R | Raw outside | Raw, log | Final outside | Final, log | p | Adjusted p |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| default | 19 | 6.8 | 1194 | 0.037 | 0.0054 | 0.00019 |
| mean | 19 | 6.8 | 1302 | 3.4 | 0.21 | 0.00035 |

Statuses: {'ok': 40056, 'zero_exon_or_others': 18144, 'zero_group': 5964, 'low_fitted_mean': 4737, 'zero_gene_sample': 1562}.
Fallback optimizer: no bins, so its limit is not judged.

## pasilla-library

| Largest difference from R | Raw outside | Raw, log | Final outside | Final, log | p | Adjusted p |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| default | 21 | 1.6 | 17 | 0.018 | 0.0037 | 0.00032 |
| mean | 21 | 1.6 | 3 | 0.0011 | 4.8e-05 | 4.3e-06 |

Statuses: {'ok': 39353, 'zero_exon_or_others': 18144, 'zero_group': 5964, 'low_fitted_mean': 5440, 'zero_gene_sample': 1562}.
Fallback optimizer: no bins, so its limit is not judged.

Peak memory of the whole comparison: 258 MB.
