| Samples | Run | Splits with a false exon call, padj < 0.05 | At padj < 0.1 | With a false gene, q < 0.05 | False exon calls, mean | median | most | p < 0.05 |
| --- | --- | --- | --- | --- | ---: | ---: | ---: | ---: |
| 3 against 3 | Exonara, default | 83 of 100, 83% (74% to 89%) | 87 of 100, 87% (79% to 92%) | 83 of 100, 83% (74% to 89%) | 55.3 | 4 | 938 | 5.0% |
| 5 against 5 | Exonara, default | 57 of 100, 57% (47% to 66%) | 65 of 100, 65% (55% to 74%) | 57 of 100, 57% (47% to 66%) | 19.6 | 1 | 599 | 4.5% |
| 3 against 3 | Exonara, padj below 0.01 | 72 of 100, 72% (63% to 80%) | not measured | 72 of 100, 72% (63% to 80%) | 22.2 | 2 | 453 |  |
| 5 against 5 | Exonara, padj below 0.01 | 44 of 100, 44% (35% to 54%) | not measured | 44 of 100, 44% (35% to 54%) | 5.8 | 0 | 249 |  |
| 3 against 3 | Exonara, padj below 0.001 | 59 of 100, 59% (49% to 68%) | not measured | 59 of 100, 59% (49% to 68%) | 8.2 | 1 | 217 |  |
| 5 against 5 | Exonara, padj below 0.001 | 27 of 100, 27% (19% to 36%) | not measured | 27 of 100, 27% (19% to 36%) | 1.9 | 0 | 94 |  |
| 3 against 3 | Exonara, count filter | 69 of 100, 69% (59% to 77%) | 74 of 100, 74% (65% to 82%) | 69 of 100, 69% (59% to 77%) | 45.3 | 2 | 928 | 5.9% |
| 5 against 5 | Exonara, count filter | 41 of 100, 41% (32% to 51%) | 47 of 100, 47% (38% to 57%) | 41 of 100, 41% (32% to 51%) | 14.7 | 0 | 546 | 5.1% |
| 3 against 3 | Exonara, gene step first | 79 of 100, 79% (70% to 86%) | not measured | 83 of 100, 83% (74% to 89%) | 35.5 | 3 | 600 |  |
| 5 against 5 | Exonara, gene step first | 53 of 100, 53% (43% to 62%) | not measured | 57 of 100, 57% (47% to 66%) | 11.4 | 1 | 364 |  |
| 3 against 3 | Exonara, padj below 0.05 and twofold | 71 of 100, 71% (61% to 79%) | not measured | 71 of 100, 71% (61% to 79%) | 21.1 | 2 | 457 |  |
| 5 against 5 | Exonara, padj below 0.05 and twofold | 40 of 100, 40% (31% to 50%) | not measured | 40 of 100, 40% (31% to 50%) | 6.4 | 0 | 227 |  |
| 3 against 3 | Exonara, mean trend, no filter | 69 of 100, 69% (59% to 77%) | 72 of 100, 72% (63% to 80%) | 69 of 100, 69% (59% to 77%) | 24.2 | 1 | 603 | 4.3% |
| 5 against 5 | Exonara, mean trend, no filter | 48 of 100, 48% (38% to 58%) | 55 of 100, 55% (45% to 64%) | 48 of 100, 48% (38% to 58%) | 9.8 | 0 | 394 | 4.2% |

The splits that DEXSeq tested as well:

| Samples | Run | Splits with a false exon call, padj < 0.05 | At padj < 0.1 | With a false gene, q < 0.05 | False exon calls, mean | median | most | p < 0.05 |
| --- | --- | --- | --- | --- | ---: | ---: | ---: | ---: |
| 3 against 3 | Exonara, default | 16 of 20, 80% (58% to 92%) | 16 of 20, 80% (58% to 92%) | 16 of 20, 80% (58% to 92%) | 52.0 | 3 | 472 | 4.8% |
| 5 against 5 | Exonara, default | 7 of 20, 35% (18% to 57%) | 8 of 20, 40% (22% to 61%) | 7 of 20, 35% (18% to 57%) | 16.4 | 0 | 251 | 4.1% |
| 3 against 3 | DEXSeq, default | 16 of 20, 80% (58% to 92%) | 16 of 20, 80% (58% to 92%) | 16 of 20, 80% (58% to 92%) | 52.0 | 3 | 472 | 4.8% |
| 5 against 5 | DEXSeq, default | 7 of 20, 35% (18% to 57%) | 8 of 20, 40% (22% to 61%) | 7 of 20, 35% (18% to 57%) | 16.5 | 0 | 251 | 4.2% |

Splits in which the two call other bins:

- 5 against 5, split 15, padj < 0.05: Exonara 2, DEXSeq 5, shared 2; only in one: ENSG00000162747.9:E016, ENSG00000173801.16:E007, ENSG00000196975.15:E028
- 5 against 5, split 15, padj < 0.10: Exonara 4, DEXSeq 6, shared 4; only in one: ENSG00000173801.16:E007, ENSG00000270550.1:E002

All usable genes, first 10 splits:

| Samples | Run | Splits with a false exon call, padj < 0.05 | At padj < 0.1 | With a false gene, q < 0.05 | False exon calls, mean | median | most | p < 0.05 |
| --- | --- | --- | --- | --- | ---: | ---: | ---: | ---: |
| 3 against 3 | Exonara | 10 of 10, 100% (72% to 100%) | 10 of 10, 100% (72% to 100%) | 10 of 10, 100% (72% to 100%) | 695.7 | 100.5 | 4436 | 5.4% |
| 5 against 5 | Exonara | 9 of 10, 90% (60% to 98%) | 9 of 10, 90% (60% to 98%) | 9 of 10, 90% (60% to 98%) | 303.3 | 4.5 | 2383 | 4.7% |

Trend used with the defaults:

- 3 against 3, parametric: 100
- 5 against 5, mean: 5
- 5 against 5, parametric: 95
