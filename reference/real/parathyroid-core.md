# Batched core against DEXSeq

Written by `reference/core/compare.py` with the limits in `docs/core-protocol.md`.
DEXSeq 1.58.0, DESeq2 1.52.0, R 4.6.1; Exonara 0.2.0rc1 (source 35138afb8f64), Python 3.11.18, NumPy 2.4.6, SciPy 1.17.1, pandas 3.1.2.

| Data | Result | Tested, Python / R | Calls at 0.1, Python / R / shared | Gene calls | CPU s, Python / R |
| --- | --- | ---: | ---: | ---: | ---: |
| parathyroid-DPN | PASS | 418,621 / 418,621 | 52 / 52 / 52 | 36 / 36 / 36 | 901.7 / 6914.3 |

## parathyroid-DPN

| Largest difference from R | Raw outside | Raw, log | Final outside | Final, log | p | Adjusted p |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| default | 21 | 7.1 | 18 | 0.0016 | 0.00018 | 1e-05 |
| mean | 21 | 7.1 | 13 | 0.0015 | 0.00017 | 1.8e-08 |

Statuses: {'ok': 269889, 'zero_exon_or_others': 208065, 'low_fitted_mean': 86124, 'zero_group': 48000, 'zero_gene_sample': 14608}.
Fallback optimizer: no bins, so its limit is not judged.

Peak memory of the whole comparison: 1497 MB.
