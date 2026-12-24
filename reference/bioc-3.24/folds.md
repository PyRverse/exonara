# Exon fold changes compared with DEXSeq

Made by compare.py. The limits are in docs/output-protocol.md.

## blocked-batch

| Check | Result | Measured |
| --- | --- | --- |
| usage_a, converged | pass | bins 552, outside 0, largest 9.59e-08 |
| usage_a, limit | pass | bins 4, outside 0, largest 5.31e-09 |
| usage_a, missing | pass | outside 0 |
| usage_b, converged | pass | bins 552, outside 0, largest 4.46e-08 |
| usage_b, limit | pass | bins 4, outside 0, largest 1.61e-09 |
| usage_b, missing | pass | outside 0 |
| log2fold_b_a, converged | pass | bins 552, outside 0, largest 6.38e-08 |
| log2fold_b_a, limit | pass | bins 4, outside 0, largest 2.29e-09 |
| log2fold_b_a, shipped | pass | bins 552, outside 0, largest 0.0027 |
| log2fold_b_a, shipped in general | pass | beyond 0.001 3, largest 0.0027 |
| log2fold_b_a, missing | pass | outside 0 |
| log2fold_b_a, no reads in one group | pass | bins 1, outside 0, outside in genes without any read in that group 0 |

- log2fold_b_a, R's size for bins without reads in one group, if their gene has some: 10.2 to 10.2, 0 of 1 below 7
- log2fold_b_a, bins beside empty bins, against R as released: 4 bins, largest 0.00757, 0 beyond 0.1, 0 with another sign
- fits that failed in R: {'shipped': 0, 'converged': 0, 'limit': 0}

## blocked-condition

| Check | Result | Measured |
| --- | --- | --- |
| usage_control, converged | pass | bins 529, outside 0, largest 1.5e-08 |
| usage_control, limit | pass | bins 20, outside 0, largest 7.82e-09 |
| usage_control, missing | **fail** | outside 2, only bin of the gene with reads in every group 2 |
| usage_treated, converged | pass | bins 529, outside 0, largest 1.66e-08 |
| usage_treated, limit | pass | bins 20, outside 0, largest 6.65e-10 |
| usage_treated, missing | **fail** | outside 2, only bin of the gene with reads in every group 2 |
| log2fold_treated_control, converged | pass | bins 529, outside 0, largest 1.03e-08 |
| log2fold_treated_control, limit | pass | bins 20, outside 0, largest 1.49e-08 |
| log2fold_treated_control, shipped | pass | bins 529, outside 0, largest 0.00272 |
| log2fold_treated_control, shipped in general | pass | beyond 0.001 2, largest 0.00272 |
| log2fold_treated_control, missing | **fail** | outside 2, only bin of the gene with reads in every group 2 |
| log2fold_treated_control, no reads in one group | pass | bins 6, outside 0, outside in genes without any read in that group 0 |
| whole run | pass | bins 529, beyond 0.001 2, largest 0.00271, other sign 0 |

- usage_control, beside empty bins without a value in R: 2
- usage_treated, beside empty bins without a value in R: 2
- log2fold_treated_control, beside empty bins without a value in R: 2
- log2fold_treated_control, R's size for bins without reads in one group, if their gene has some: 11.4 to 19.6, 0 of 6 below 7
- log2fold_treated_control, bins beside empty bins, against R as released: 20 bins, largest 0.0759, 0 beyond 0.1, 1 with another sign
- log2fold_treated_control, only bin of its gene with reads in every group: 2 bins, 2 missing here; R as released gives up to 0.997, 2 beyond 0.1
- fits that failed in R: {'shipped': 0, 'converged': 0, 'limit': 0}
- odds ratio with the other sign than DEXSeq's fold change: 45

## large-gene-condition-1e+06

| Check | Result | Measured |
| --- | --- | --- |
| usage_control, converged | pass | bins 773, outside 0, largest 6.63e-08 |
| usage_control, limit | not judged | bins 0, outside 0 |
| usage_control, missing | pass | outside 0 |
| usage_treated, converged | pass | bins 773, outside 0, largest 1.83e-07 |
| usage_treated, limit | not judged | bins 0, outside 0 |
| usage_treated, missing | pass | outside 0 |
| log2fold_treated_control, converged | pass | bins 773, outside 0, largest 4.16e-08 |
| log2fold_treated_control, limit | not judged | bins 0, outside 0 |
| log2fold_treated_control, shipped | pass | bins 773, outside 0, largest 0.000213 |
| log2fold_treated_control, shipped in general | pass | beyond 0.001 0, largest 0.000213 |
| log2fold_treated_control, missing | pass | outside 0 |
| log2fold_treated_control, no reads in one group | not judged | bins 0, outside 0, outside in genes without any read in that group 0 |

- fits that failed in R: {'shipped': 0, 'converged': 0, 'limit': 0}

## large-gene-condition

| Check | Result | Measured |
| --- | --- | --- |
| usage_control, converged | pass | bins 773, outside 0, largest 6.63e-08 |
| usage_control, limit | not judged | bins 0, outside 0 |
| usage_control, missing | pass | outside 0 |
| usage_treated, converged | pass | bins 773, outside 0, largest 1.83e-07 |
| usage_treated, limit | not judged | bins 0, outside 0 |
| usage_treated, missing | pass | outside 0 |
| log2fold_treated_control, converged | pass | bins 773, outside 0, largest 4.16e-08 |
| log2fold_treated_control, limit | not judged | bins 0, outside 0 |
| log2fold_treated_control, shipped | pass | bins 773, outside 0, largest 0.000213 |
| log2fold_treated_control, shipped in general | pass | beyond 0.001 0, largest 0.000213 |
| log2fold_treated_control, missing | pass | outside 0 |
| log2fold_treated_control, no reads in one group | not judged | bins 0, outside 0, outside in genes without any read in that group 0 |

- fits that failed in R: {'shipped': 0, 'converged': 0, 'limit': 0}

## pasilla-condition

| Check | Result | Measured |
| --- | --- | --- |
| usage_control, converged | pass | bins 35211, outside 0, largest 3.16e-07 |
| usage_control, limit | pass | bins 11005, outside 0, largest 6.97e-08 |
| usage_control, missing | **fail** | outside 1104, in genes without any read in that group 164, in genes with no bin with reads in every group 308, only bin of the gene with reads in every group 632 |
| usage_knockdown, converged | pass | bins 35211, outside 0, largest 1.95e-07 |
| usage_knockdown, limit | pass | bins 11005, outside 0, largest 5.47e-08 |
| usage_knockdown, missing | **fail** | outside 1167, in genes without any read in that group 265, in genes with no bin with reads in every group 270, only bin of the gene with reads in every group 632 |
| log2fold_knockdown_control, converged | pass | bins 35211, outside 0, largest 4.54e-07 |
| log2fold_knockdown_control, limit | pass | bins 11005, outside 0, largest 2.26e-07 |
| log2fold_knockdown_control, shipped | pass | bins 35211, outside 0, largest 0.015 |
| log2fold_knockdown_control, shipped in general | **fail** | beyond 0.001 622, largest 0.015 |
| log2fold_knockdown_control, missing | **fail** | outside 1061, in genes without any read in that group 429, only bin of the gene with reads in every group 632 |
| log2fold_knockdown_control, no reads in one group | **fail** | bins 5471, outside 429, outside in genes without any read in that group 429 |
| whole run | **fail** | bins 35211, beyond 0.001 622, largest 0.015, other sign 0 |

- usage_control, beside empty bins without a value in R: 632
- usage_knockdown, beside empty bins without a value in R: 632
- log2fold_knockdown_control, beside empty bins without a value in R: 632
- log2fold_knockdown_control, R's size for bins without reads in one group, if their gene has some: 1.21 to 23, 250 of 5042 below 7
- log2fold_knockdown_control, bins beside empty bins, against R as released: 11005 bins, largest 1.3, 678 beyond 0.1, 180 with another sign
- log2fold_knockdown_control, only bin of its gene with reads in every group: 632 bins, 632 missing here; R as released gives up to 4.57, 503 beyond 0.1
- fits that failed in R: {'shipped': 0, 'converged': 360, 'limit': 0}
- odds ratio with the other sign than DEXSeq's fold change: 2370

## sparse-condition

| Check | Result | Measured |
| --- | --- | --- |
| usage_female, converged | pass | bins 514, outside 0, largest 7.7e-08 |
| usage_female, limit | pass | bins 189, outside 0, largest 5.6e-08 |
| usage_female, missing | **fail** | outside 21, in genes without any read in that group 6, in genes with no bin with reads in every group 4, only bin of the gene with reads in every group 11 |
| usage_male, converged | pass | bins 514, outside 0, largest 1.4e-08 |
| usage_male, limit | pass | bins 189, outside 0, largest 3.38e-08 |
| usage_male, missing | **fail** | outside 20, in genes without any read in that group 4, in genes with no bin with reads in every group 5, only bin of the gene with reads in every group 11 |
| log2fold_male_female, converged | pass | bins 514, outside 0, largest 1.56e-07 |
| log2fold_male_female, limit | pass | bins 189, outside 0, largest 1.46e-07 |
| log2fold_male_female, shipped | pass | bins 514, outside 0, largest 0.0159 |
| log2fold_male_female, shipped in general | **fail** | beyond 0.001 19, largest 0.0159 |
| log2fold_male_female, missing | **fail** | outside 21, in genes without any read in that group 10, only bin of the gene with reads in every group 11 |
| log2fold_male_female, no reads in one group | **fail** | bins 111, outside 10, outside in genes without any read in that group 10 |

- usage_female, beside empty bins without a value in R: 11
- usage_male, beside empty bins without a value in R: 11
- log2fold_male_female, beside empty bins without a value in R: 11
- log2fold_male_female, R's size for bins without reads in one group, if their gene has some: 6.58 to 16.3, 1 of 101 below 7
- log2fold_male_female, bins beside empty bins, against R as released: 189 bins, largest 0.639, 78 beyond 0.1, 8 with another sign
- log2fold_male_female, only bin of its gene with reads in every group: 11 bins, 11 missing here; R as released gives up to 1.87, 10 beyond 0.1
- fits that failed in R: {'shipped': 0, 'converged': 1, 'limit': 0}

## three-group-condition-control

| Check | Result | Measured |
| --- | --- | --- |
| usage_control, converged | pass | bins 530, outside 0, largest 5.48e-08 |
| usage_control, limit | pass | bins 25, outside 0, largest 1.81e-09 |
| usage_control, missing | **fail** | outside 1, only bin of the gene with reads in every group 1 |
| usage_high, converged | pass | bins 530, outside 0, largest 3.25e-08 |
| usage_high, limit | pass | bins 25, outside 0, largest 2.68e-09 |
| usage_high, missing | **fail** | outside 1, only bin of the gene with reads in every group 1 |
| usage_low, converged | pass | bins 530, outside 0, largest 1.69e-07 |
| usage_low, limit | pass | bins 25, outside 0, largest 3.11e-10 |
| usage_low, missing | **fail** | outside 1, only bin of the gene with reads in every group 1 |
| log2fold_high_control, converged | pass | bins 530, outside 0, largest 1.62e-08 |
| log2fold_high_control, limit | pass | bins 25, outside 0, largest 3.73e-09 |
| log2fold_high_control, shipped | pass | bins 530, outside 0, largest 0.000477 |
| log2fold_high_control, shipped in general | pass | beyond 0.001 0, largest 0.000477 |
| log2fold_high_control, missing | **fail** | outside 1, only bin of the gene with reads in every group 1 |
| log2fold_high_control, no reads in one group | pass | bins 5, outside 0, outside in genes without any read in that group 0 |
| log2fold_low_control, converged | pass | bins 530, outside 0, largest 3.6e-08 |
| log2fold_low_control, limit | pass | bins 25, outside 0, largest 3.61e-09 |
| log2fold_low_control, shipped | pass | bins 530, outside 0, largest 0.000758 |
| log2fold_low_control, shipped in general | pass | beyond 0.001 0, largest 0.000758 |
| log2fold_low_control, missing | **fail** | outside 1, only bin of the gene with reads in every group 1 |
| log2fold_low_control, no reads in one group | pass | bins 1, outside 0, outside in genes without any read in that group 0 |

- usage_control, beside empty bins without a value in R: 1
- usage_high, beside empty bins without a value in R: 1
- usage_low, beside empty bins without a value in R: 1
- log2fold_high_control, beside empty bins without a value in R: 1
- log2fold_high_control, R's size for bins without reads in one group, if their gene has some: 14.8 to 18.7, 0 of 5 below 7
- log2fold_high_control, bins beside empty bins, against R as released: 25 bins, largest 2.41, 22 beyond 0.1, 5 with another sign
- log2fold_high_control, only bin of its gene with reads in every group: 1 bins, 1 missing here; R as released gives up to 3.39, 1 beyond 0.1
- log2fold_low_control, beside empty bins without a value in R: 1
- log2fold_low_control, R's size for bins without reads in one group, if their gene has some: 10.6 to 10.6, 0 of 1 below 7
- log2fold_low_control, bins beside empty bins, against R as released: 25 bins, largest 0.142, 3 beyond 0.1, 0 with another sign
- log2fold_low_control, only bin of its gene with reads in every group: 1 bins, 1 missing here; R as released gives up to 0.0452, 0 beyond 0.1
- fits that failed in R: {'shipped': 0, 'converged': 2, 'limit': 0}

## three-group-condition-high

| Check | Result | Measured |
| --- | --- | --- |
| usage_high, converged | pass | bins 530, outside 0, largest 3.25e-08 |
| usage_high, limit | pass | bins 25, outside 0, largest 2.68e-09 |
| usage_high, missing | **fail** | outside 1, only bin of the gene with reads in every group 1 |
| usage_control, converged | pass | bins 530, outside 0, largest 5.48e-08 |
| usage_control, limit | pass | bins 25, outside 0, largest 1.81e-09 |
| usage_control, missing | **fail** | outside 1, only bin of the gene with reads in every group 1 |
| usage_low, converged | pass | bins 530, outside 0, largest 1.69e-07 |
| usage_low, limit | pass | bins 25, outside 0, largest 3.11e-10 |
| usage_low, missing | **fail** | outside 1, only bin of the gene with reads in every group 1 |
| log2fold_control_high, converged | pass | bins 530, outside 0, largest 1.62e-08 |
| log2fold_control_high, limit | pass | bins 25, outside 0, largest 3.73e-09 |
| log2fold_control_high, shipped | pass | bins 530, outside 0, largest 0.000477 |
| log2fold_control_high, shipped in general | pass | beyond 0.001 0, largest 0.000477 |
| log2fold_control_high, missing | **fail** | outside 1, only bin of the gene with reads in every group 1 |
| log2fold_control_high, no reads in one group | pass | bins 5, outside 0, outside in genes without any read in that group 0 |
| log2fold_low_high, converged | pass | bins 530, outside 0, largest 5.22e-08 |
| log2fold_low_high, limit | pass | bins 25, outside 0, largest 3.7e-09 |
| log2fold_low_high, shipped | pass | bins 530, outside 0, largest 0.000762 |
| log2fold_low_high, shipped in general | pass | beyond 0.001 0, largest 0.000762 |
| log2fold_low_high, missing | **fail** | outside 1, only bin of the gene with reads in every group 1 |
| log2fold_low_high, no reads in one group | pass | bins 6, outside 0, outside in genes without any read in that group 0 |

- usage_high, beside empty bins without a value in R: 1
- usage_control, beside empty bins without a value in R: 1
- usage_low, beside empty bins without a value in R: 1
- log2fold_control_high, beside empty bins without a value in R: 1
- log2fold_control_high, R's size for bins without reads in one group, if their gene has some: 14.8 to 18.7, 0 of 5 below 7
- log2fold_control_high, bins beside empty bins, against R as released: 25 bins, largest 2.41, 22 beyond 0.1, 5 with another sign
- log2fold_control_high, only bin of its gene with reads in every group: 1 bins, 1 missing here; R as released gives up to 3.39, 1 beyond 0.1
- log2fold_low_high, beside empty bins without a value in R: 1
- log2fold_low_high, R's size for bins without reads in one group, if their gene has some: 10.5 to 19.1, 0 of 6 below 7
- log2fold_low_high, bins beside empty bins, against R as released: 25 bins, largest 2.46, 25 beyond 0.1, 9 with another sign
- log2fold_low_high, only bin of its gene with reads in every group: 1 bins, 1 missing here; R as released gives up to 3.35, 1 beyond 0.1
- fits that failed in R: {'shipped': 0, 'converged': 2, 'limit': 0}

## two-group-condition-0

| Check | Result | Measured |
| --- | --- | --- |
| usage_control, converged | pass | bins 564, outside 0, largest 1.45e-07 |
| usage_control, limit | **fail** | bins 23, outside 1, largest 8.92 |
| usage_control, missing | pass | outside 0 |
| usage_treated, converged | pass | bins 564, outside 0, largest 8.58e-08 |
| usage_treated, limit | **fail** | bins 23, outside 1, largest inf |
| usage_treated, missing | pass | outside 0 |
| log2fold_treated_control, converged | pass | bins 564, outside 0, largest 4.86e-08 |
| log2fold_treated_control, limit | **fail** | bins 23, outside 1, largest inf |
| log2fold_treated_control, shipped | pass | bins 564, outside 0, largest 0.00312 |
| log2fold_treated_control, shipped in general | **fail** | beyond 0.001 7, largest 0.00312 |
| log2fold_treated_control, missing | pass | outside 0 |
| log2fold_treated_control, no reads in one group | pass | bins 6, outside 0, outside in genes without any read in that group 0 |

- log2fold_treated_control, R's size for bins without reads in one group, if their gene has some: 11.2 to 21.6, 0 of 6 below 7
- log2fold_treated_control, bins beside empty bins, against R as released: 23 bins, largest inf, 1 beyond 0.1, 0 with another sign
- fits that failed in R: {'shipped': 0, 'converged': 0, 'limit': 0}

## two-group-condition

| Check | Result | Measured |
| --- | --- | --- |
| usage_control, converged | pass | bins 564, outside 0, largest 3.75e-08 |
| usage_control, limit | pass | bins 22, outside 0, largest 4.83e-09 |
| usage_control, missing | **fail** | outside 1, only bin of the gene with reads in every group 1 |
| usage_treated, converged | pass | bins 564, outside 0, largest 7.82e-08 |
| usage_treated, limit | pass | bins 22, outside 0, largest 3.5e-10 |
| usage_treated, missing | **fail** | outside 1, only bin of the gene with reads in every group 1 |
| log2fold_treated_control, converged | pass | bins 564, outside 0, largest 3.97e-08 |
| log2fold_treated_control, limit | pass | bins 22, outside 0, largest 8.24e-09 |
| log2fold_treated_control, shipped | pass | bins 564, outside 0, largest 0.00226 |
| log2fold_treated_control, shipped in general | **fail** | beyond 0.001 6, largest 0.00226 |
| log2fold_treated_control, missing | **fail** | outside 1, only bin of the gene with reads in every group 1 |
| log2fold_treated_control, no reads in one group | pass | bins 6, outside 0, outside in genes without any read in that group 0 |
| whole run | **fail** | bins 564, beyond 0.001 6, largest 0.00223, other sign 0 |
| fitted expression | pass | bins 564, outside 0, largest 2.22e-05 |

- usage_control, beside empty bins without a value in R: 1
- usage_treated, beside empty bins without a value in R: 1
- log2fold_treated_control, beside empty bins without a value in R: 1
- log2fold_treated_control, R's size for bins without reads in one group, if their gene has some: 11.5 to 20.9, 0 of 6 below 7
- log2fold_treated_control, bins beside empty bins, against R as released: 22 bins, largest 0.261, 9 beyond 0.1, 3 with another sign
- log2fold_treated_control, only bin of its gene with reads in every group: 1 bins, 1 missing here; R as released gives up to 0.98, 1 beyond 0.1
- fits that failed in R: {'shipped': 0, 'converged': 1, 'limit': 0}
- odds ratio with the other sign than DEXSeq's fold change: 37
