# Exon fold changes compared with DEXSeq

Made by compare.py. The limits are in docs/output-protocol.md.

## parathyroid-DPN-condition

| Check | Result | Measured |
| --- | --- | --- |
| usage_control, converged | pass | bins 96811, outside 0, largest 4.79e-07 |
| usage_control, limit | pass | bins 273510, outside 0, largest 5.31e-07 |
| usage_control, missing | **fail** | outside 4389, in genes without any read in that group 1992, in genes with no bin with reads in every group 884, only bin of the gene with reads in every group 1508, for another reason 5 |
| usage_treated, converged | pass | bins 96811, outside 0, largest 6.03e-07 |
| usage_treated, limit | pass | bins 273510, outside 0, largest 5.77e-07 |
| usage_treated, missing | **fail** | outside 3202, in genes without any read in that group 616, in genes with no bin with reads in every group 1073, only bin of the gene with reads in every group 1508, for another reason 5 |
| log2fold_treated_control, converged | **fail** | bins 96811, outside 1, largest 1.66e-06 |
| log2fold_treated_control, limit | **fail** | bins 273510, outside 4, largest 1.97e-06 |
| log2fold_treated_control, shipped | **fail** | bins 96811, outside 1, largest 0.0348 |
| log2fold_treated_control, shipped in general | **fail** | beyond 0.001 2187, largest 0.0348 |
| log2fold_treated_control, missing | **fail** | outside 4121, in genes without any read in that group 2608, only bin of the gene with reads in every group 1508, for another reason 5 |
| log2fold_treated_control, no reads in one group | **fail** | bins 46787, outside 2608, outside in genes without any read in that group 2608 |
| whole run | **fail** | bins 96816, beyond 0.001 2187, largest 0.0348, other sign 0 |

- usage_control, beside empty bins without a value in R: 1508
- usage_treated, beside empty bins without a value in R: 1508
- log2fold_treated_control, beside empty bins without a value in R: 1508
- log2fold_treated_control, R's size for bins without reads in one group, if their gene has some: 1.85 to 30.1, 1142 of 44179 below 7
- log2fold_treated_control, bins beside empty bins, against R as released: 273510 bins, largest 3.95, 4413 beyond 0.1, 1274 with another sign
- log2fold_treated_control, only bin of its gene with reads in every group: 1508 bins, 1508 missing here; R as released gives up to 6.22, 1282 beyond 0.1
- fits that failed in R: {'shipped': 1, 'converged': 7972, 'limit': 1}
- bins missing in R outside genes with empty bins: ['ENSG00000152266:E001', 'ENSG00000152266:E002', 'ENSG00000152266:E003', 'ENSG00000152266:E004', 'ENSG00000152266:E005']
- odds ratio with the other sign than DEXSeq's fold change: 7769
