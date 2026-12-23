# Exon fold changes compared with DEXSeq

Made by compare.py. The limits are in docs/output-protocol.md.

## hnrnpc-condition

| Check | Result | Measured |
| --- | --- | --- |
| usage_control, converged | pass | bins 1445, outside 0, largest 1.66e-09 |
| usage_control, limit | pass | bins 9971, outside 0, largest 1.93e-08 |
| usage_control, missing | **fail** | outside 104, in genes without any read in that group 47, in genes with no bin with reads in every group 14, only bin of the gene with reads in every group 43 |
| usage_knockdown, converged | pass | bins 1445, outside 0, largest 1.06e-08 |
| usage_knockdown, limit | pass | bins 9971, outside 0, largest 1.83e-08 |
| usage_knockdown, missing | **fail** | outside 100, in genes without any read in that group 45, in genes with no bin with reads in every group 12, only bin of the gene with reads in every group 43 |
| log2fold_knockdown_control, converged | pass | bins 1445, outside 0, largest 1.24e-08 |
| log2fold_knockdown_control, limit | pass | bins 9971, outside 0, largest 5.18e-08 |
| log2fold_knockdown_control, shipped | pass | bins 1445, outside 0, largest 0.00569 |
| log2fold_knockdown_control, shipped in general | pass | beyond 0.001 14, largest 0.00569 |
| log2fold_knockdown_control, missing | **fail** | outside 135, in genes without any read in that group 92, only bin of the gene with reads in every group 43 |
| log2fold_knockdown_control, no reads in one group | **fail** | bins 1648, outside 92, outside in genes without any read in that group 92 |
| whole run | pass | bins 1445, beyond 0.001 14, largest 0.00569, other sign 0 |

- usage_control, beside empty bins without a value in R: 43
- usage_knockdown, beside empty bins without a value in R: 43
- log2fold_knockdown_control, beside empty bins without a value in R: 43
- log2fold_knockdown_control, R's size for bins without reads in one group, if their gene has some: 4.93 to 18.7, 17 of 1556 below 7
- log2fold_knockdown_control, bins beside empty bins, against R as released: 9971 bins, largest 0.428, 62 beyond 0.1, 14 with another sign
- log2fold_knockdown_control, only bin of its gene with reads in every group: 43 bins, 43 missing here; R as released gives up to 4.49, 37 beyond 0.1
- fits that failed in R: {'shipped': 0, 'converged': 269, 'limit': 0}
- odds ratio with the other sign than DEXSeq's fold change: 44

## hnrnpc-featurecounts-condition

| Check | Result | Measured |
| --- | --- | --- |
| usage_control, converged | pass | bins 1673, outside 0, largest 5.83e-09 |
| usage_control, limit | pass | bins 10435, outside 0, largest 1.07e-07 |
| usage_control, missing | **fail** | outside 103, in genes without any read in that group 48, in genes with no bin with reads in every group 13, only bin of the gene with reads in every group 42 |
| usage_knockdown, converged | pass | bins 1673, outside 0, largest 1.29e-08 |
| usage_knockdown, limit | pass | bins 10435, outside 0, largest 1.87e-07 |
| usage_knockdown, missing | **fail** | outside 103, in genes without any read in that group 50, in genes with no bin with reads in every group 11, only bin of the gene with reads in every group 42 |
| log2fold_knockdown_control, converged | pass | bins 1673, outside 0, largest 2.97e-08 |
| log2fold_knockdown_control, limit | pass | bins 10435, outside 0, largest 3.42e-07 |
| log2fold_knockdown_control, shipped | pass | bins 1673, outside 0, largest 0.00554 |
| log2fold_knockdown_control, shipped in general | pass | beyond 0.001 15, largest 0.00554 |
| log2fold_knockdown_control, missing | **fail** | outside 140, in genes without any read in that group 98, only bin of the gene with reads in every group 42 |
| log2fold_knockdown_control, no reads in one group | **fail** | bins 1666, outside 98, outside in genes without any read in that group 98 |
| whole run | pass | bins 1673, beyond 0.001 15, largest 0.00554, other sign 0 |

- usage_control, beside empty bins without a value in R: 42
- usage_knockdown, beside empty bins without a value in R: 42
- log2fold_knockdown_control, beside empty bins without a value in R: 42
- log2fold_knockdown_control, R's size for bins without reads in one group, if their gene has some: 4.93 to 23.7, 10 of 1568 below 7
- log2fold_knockdown_control, bins beside empty bins, against R as released: 10435 bins, largest 0.502, 63 beyond 0.1, 13 with another sign
- log2fold_knockdown_control, only bin of its gene with reads in every group: 42 bins, 42 missing here; R as released gives up to 4.48, 31 beyond 0.1
- fits that failed in R: {'shipped': 0, 'converged': 264, 'limit': 0}
- odds ratio with the other sign than DEXSeq's fold change: 56

## hnrnpc-runs-condition

| Check | Result | Measured |
| --- | --- | --- |
| usage_control, converged | pass | bins 1445, outside 0, largest 9.98e-09 |
| usage_control, limit | pass | bins 9971, outside 0, largest 3.31e-07 |
| usage_control, missing | **fail** | outside 104, in genes without any read in that group 47, in genes with no bin with reads in every group 14, only bin of the gene with reads in every group 43 |
| usage_knockdown, converged | pass | bins 1445, outside 0, largest 2.42e-08 |
| usage_knockdown, limit | pass | bins 9971, outside 0, largest 3.26e-07 |
| usage_knockdown, missing | **fail** | outside 100, in genes without any read in that group 45, in genes with no bin with reads in every group 12, only bin of the gene with reads in every group 43 |
| log2fold_knockdown_control, converged | pass | bins 1445, outside 0, largest 7.02e-08 |
| log2fold_knockdown_control, limit | **fail** | bins 9971, outside 1, largest 2.01e-06 |
| log2fold_knockdown_control, shipped | pass | bins 1445, outside 0, largest 0.00537 |
| log2fold_knockdown_control, shipped in general | **fail** | beyond 0.001 17, largest 0.00537 |
| log2fold_knockdown_control, missing | **fail** | outside 135, in genes without any read in that group 92, only bin of the gene with reads in every group 43 |
| log2fold_knockdown_control, no reads in one group | **fail** | bins 1648, outside 92, outside in genes without any read in that group 92 |
| whole run | **fail** | bins 1445, beyond 0.001 17, largest 0.00537, other sign 0 |

- usage_control, beside empty bins without a value in R: 43
- usage_knockdown, beside empty bins without a value in R: 43
- log2fold_knockdown_control, beside empty bins without a value in R: 43
- log2fold_knockdown_control, R's size for bins without reads in one group, if their gene has some: 5.68 to 18.7, 27 of 1556 below 7
- log2fold_knockdown_control, bins beside empty bins, against R as released: 9971 bins, largest 1.08, 65 beyond 0.1, 16 with another sign
- log2fold_knockdown_control, only bin of its gene with reads in every group: 43 bins, 43 missing here; R as released gives up to 5.28, 36 beyond 0.1
- fits that failed in R: {'shipped': 0, 'converged': 267, 'limit': 0}
- odds ratio with the other sign than DEXSeq's fold change: 34
- of these, called at 0.1: 1
