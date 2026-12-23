# Batched core against DEXSeq

Written by `reference/core/compare.py` with the limits in `docs/core-protocol.md`.
DEXSeq 1.58.0, DESeq2 1.52.0, R 4.6.1; Exonara 0.1.0rc2 (source fe24c5c8e943), Python 3.11.18, NumPy 2.4.6, SciPy 1.17.1, pandas 3.1.2.

| Data | Result | Tested, Python / R | Calls at 0.1, Python / R / shared | Gene calls | CPU s, Python / R |
| --- | --- | ---: | ---: | ---: | ---: |
| blocked | PASS | 557 / 557 | 40 / 40 / 40 | 18 / 18 / 18 | 1.9 / 15.0 |
| numeric | PASS | 542 / 542 | 42 / 42 / 42 | 16 / 16 / 16 | 2.0 / 14.7 |
| sparse | PASS | 825 / 825 | 6 / 6 / 6 | 5 / 5 / 5 | 1.4 / 13.2 |
| three-group | PASS | 562 / 562 | 47 / 47 / 47 | 18 / 18 / 18 | 1.5 / 10.1 |
| two-by-three | PASS | 614 / 614 | 26 / 26 / 26 | 13 / 13 / 13 | 1.4 / 12.4 |
| two-by-two | PASS | 622 / 622 | 65 / 65 / 65 | 16 / 16 / 16 | 1.2 / 15.5 |
| two-group | PASS | 593 / 593 | 45 / 45 / 45 | 16 / 16 / 16 | 1.5 / 14.4 |

## blocked

| Largest difference from R | Raw outside | Raw, log | Final outside | Final, log | p | Adjusted p |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| default | 2 | 0.041 | 183 | 0.02 | 0.0031 | 0.0069 |
| mean | 2 | 0.041 | 0 | 0.00011 | 1.7e-05 | 4.4e-05 |
| R reordered | 4 | 0.058 | 279 | 0.02 | 0.0031 | 0.0069 |

Statuses: {'ok': 539, 'low_fitted_mean': 10, 'zero_group': 8}.

## numeric

| Largest difference from R | Raw outside | Raw, log | Final outside | Final, log | p | Adjusted p |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| default | 0 | 1.3e-05 | 0 | 6.7e-06 | 5.1e-07 | 1e-08 |
| mean | 0 | 1.3e-05 | 0 | 9.7e-09 | 5.9e-10 | 1.5e-09 |
| R reordered | 1 | 0.042 | 9 | 0.00048 | 3.5e-05 | 0.00011 |

Statuses: {'ok': 526, 'zero_group': 10, 'low_fitted_mean': 6}.

## sparse

| Largest difference from R | Raw outside | Raw, log | Final outside | Final, log | p | Adjusted p |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| default | 0 | 5.5e-06 | 0 | 4.6e-13 | 5.1e-11 | 4.9e-12 |
| mean | 0 | 5.5e-06 | 0 | 4.5e-13 | 1.5e-10 | 8.3e-12 |
| R reordered | 1 | 0.03 | 791 | 0.018 | 0.0033 | 0.0095 |

Statuses: {'ok': 557, 'low_fitted_mean': 120, 'zero_group': 117, 'zero_gene_sample': 31, 'zero_exon_or_others': 9}.

## three-group

| Largest difference from R | Raw outside | Raw, log | Final outside | Final, log | p | Adjusted p |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| default | 0 | 1.3e-05 | 0 | 2.5e-06 | 1.1e-08 | 1.9e-07 |
| mean | 0 | 1.3e-05 | 0 | 3.2e-08 | 1e-08 | 4.6e-10 |
| R reordered | 1 | 0.018 | 0 | 5.1e-05 | 1.5e-05 | 4.7e-05 |

Statuses: {'ok': 553, 'zero_group': 7, 'zero_exon_or_others': 2, 'low_fitted_mean': 2}.

## two-by-three

| Largest difference from R | Raw outside | Raw, log | Final outside | Final, log | p | Adjusted p |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| default | 3 | 0.035 | 598 | 0.012 | 0.0026 | 0.0088 |
| mean | 3 | 0.035 | 0 | 6.2e-05 | 1.3e-05 | 5.1e-05 |
| R reordered | 7 | 0.053 | 601 | 0.012 | 0.0026 | 0.0091 |

Statuses: {'ok': 604, 'zero_group': 6, 'low_fitted_mean': 4, 'zero_exon_or_others': 2}.

## two-by-two

| Largest difference from R | Raw outside | Raw, log | Final outside | Final, log | p | Adjusted p |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| default | 0 | 0.00082 | 0 | 1e-06 | 1.4e-07 | 3.2e-08 |
| mean | 0 | 0.00082 | 0 | 7.5e-07 | 5.8e-08 | 1.1e-09 |
| R reordered | 2 | 0.037 | 604 | 0.0069 | 0.0016 | 0.015 |

Statuses: {'ok': 611, 'zero_group': 9, 'low_fitted_mean': 2}.

## two-group

| Largest difference from R | Raw outside | Raw, log | Final outside | Final, log | p | Adjusted p |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| default | 3 | 0.036 | 177 | 0.00073 | 0.00016 | 0.00041 |
| mean | 3 | 0.036 | 0 | 1.8e-05 | 3.7e-06 | 1.2e-05 |
| R reordered | 4 | 0.056 | 576 | 0.028 | 0.0031 | 0.0066 |

Statuses: {'ok': 577, 'low_fitted_mean': 9, 'zero_group': 7}.

Peak memory of the whole comparison: 138 MB.
