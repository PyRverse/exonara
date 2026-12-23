# Coming from DEXSeq in R

This page compares Exonara 0.1.0rc2 with DEXSeq 1.58.0. The function list is the
`NAMESPACE` file of that release. Exonara has two functions, `test_deu` and
`estimate_size_factors`, and the result class `DEUResult`.

- **supported**: does the same job within the documented limits.
- **different**: the job is done another way in Python.
- **partial**: only some of the options or cases work.
- **missing**: not available in Exonara.

## Every exported function

| DEXSeq | Exonara | Status |
| --- | --- | --- |
| `DEXSeq` | `test_deu(counts, gene_ids, condition)`, without fold changes, filtering or formulas | partial |
| `DEXSeqDataSet` | A count DataFrame and labelled Series for genes and condition; no dataset object | different |
| `DEXSeqDataSetFromHTSeq` | None; read the files into one DataFrame yourself | missing |
| `DEXSeqDataSetFromSE` | None | missing |
| `estimateSizeFactors` | `estimate_size_factors(counts)`; no `locfunc` or `geoMeans` | partial |
| `estimateDispersions` | Inside `test_deu`; mean trend only, two groups only | partial |
| `testForDEU` | Inside `test_deu`; condition effect in two groups only, no `glmGamPoi` | partial |
| `estimateExonFoldChanges` | None; `log2_usage_odds_ratio` is another quantity | missing |
| `DEXSeqResults` | `result.table`; no independent filtering, ranges, transcripts or counts | partial |
| `perGeneQValue` | None | missing |
| `plotDEXSeq` | None | missing |
| `plotMA` | None | missing |
| `DEXSeqHTML` | None | missing |
| `counts` | Your own count DataFrame | different |
| `featureCounts` | Your own count DataFrame; divide by `result.size_factors` to normalize | different |
| `featureIDs`, `exonIDs` | `result.table.index` | different |
| `geneIDs`, `groupIDs` | `result.table["gene_id"]` | different |
| `featureIDs<-`, `exonIDs<-` | Change the index of `counts` and `gene_ids` before the test | different |
| `geneIDs<-`, `groupIDs<-` | Change the `gene_ids` Series before the test | different |
| `sampleAnnotation` | Your own sample table; Exonara reads only the condition | different |
| `colData<-`, `$<-` | Change your own sample table; other columns cannot enter the model | partial |
| `[` | Select rows of `result.table`; see the warning below | different |
| `findOverlaps`, `subsetByOverlaps` | None; Exonara stores no genomic positions | missing |

DEXSeq also exports the classes `DEXSeqDataSet` and `DEXSeqResults`. The nearest
counterparts are the input tables and `DEUResult`. `plotDispEsts` and
`sizeFactors<-` come from DESeq2 and BiocGenerics. The first is missing. For the
second, pass `size_factors` to `test_deu`.

The R package also ships two Python scripts, `dexseq_prepare_annotation.py` and
`dexseq_count.py`. Exonara has no counterpart for them.

**Select genes after the test, not before.** A `DEXSeqDataSet` keeps the counts
of the other exons when you subset it. Exonara adds them up from the rows you
pass, so removing some exons of a gene changes the results of the rest. Removing
genes changes the size factors, the shared trend and the BH adjustment.

## A minimal translation

```r
dxd <- DEXSeqDataSet(counts, samples, ~ sample + exon + condition:exon,
                     featureID, groupID)
dxd <- estimateSizeFactors(dxd)
dxd <- estimateDispersions(dxd, fitType = "mean")
dxd <- testForDEU(dxd)
dxr <- DEXSeqResults(dxd, independentFiltering = FALSE)
```

```python
condition = (samples["condition"] == "treated").astype(int)
result = test_deu(counts, gene_ids, condition)
result.table
```

The R code sets `fitType` and `independentFiltering` because its defaults have no
counterpart here. Even then, the bins that Exonara leaves out have no p-value.
Those with no reads in one group, or in a gene with no reads in one sample, also do
not count towards the trend. This
[changes the dispersions and p-values of the other bins](support-matrix.md#measured-with-the-010rc2-code).

## Differences in arguments and defaults

| Topic | DEXSeq 1.58.0 | Exonara 0.1.0rc2 |
| --- | --- | --- |
| Sample names | The sample table is used in the order given | Matched by label; a mismatch is an error (after 0.1.0rc2 it names the labels) |
| Condition | Text or factor; first level is the reference | Numbers 0 (reference) and 1 |
| Design | Formulas, covariates, several groups | Two groups only |
| Dispersion trend | `parametric`, or `local`, `mean`, `glmGamPoi` | Mean only |
| Small designs | Prior variance estimated by simulation | Fewer than 6 samples need `prior_variance` or `dispersions` |
| Replicates | One group may have a single sample | At least two samples in each group |
| No reads in one group, low fitted means | Tested | Missing p-value and a status |
| Independent filtering | On, tuned for FDR 0.1 | None; BH over all finite p-values |
| Cook's distance filter | Present, but never acted in the standard designs we checked | None |
| Parallel runs | `BPPARAM` | One process |

With about three samples per group or fewer, both tools can make too many false
calls. See the [small-study warning](support-matrix.md#small-studies).

Independent filtering and the trend change which exons are called. To compare the
two tools, use the settings in the R code above.

## Differences in the output

| DEXSeq column | Exonara column |
| --- | --- |
| `groupID` | `gene_id` |
| `featureID` | the index, exactly as in your count table |
| `exonBaseMean` | `exon_base_mean` |
| `dispersion` | `dispersion`, with `dispersion_raw`, `dispersion_trend` and `dispersion_outlier` |
| `stat`, `pvalue`, `padj` | the same names |
| `log2fold_*` and usage per condition | none |
| `genomicData`, `countData`, `transcripts` | none |
| none | `status`, the reason for a missing result |

`log2_usage_odds_ratio` is not DEXSeq's fold change. In the 498-bin example of
the DEXSeq vignette it had the opposite sign for 31 of the 381 bins that Exonara
tested.

Check `result.diagnostics["status_counts"]` after every run. Missing results are
not reported as warnings. The [support matrix](support-matrix.md#bins-returned-as-missing)
shows how many bins this can affect.

## Speed

Exonara fits one bin at a time and is slower than DEXSeq on typical small studies.
On one core of a busy machine, 795 Pasilla bins with 7 samples took 45 s against
28 s for DEXSeq with a mean trend. For 2,400 simulated bins with 6 samples it was
105 s against 11 to 16 s. The gap grows with the number of bins.

## Other Python tools

We looked for other tools on 2026-12-22. We found no other Python port of
DEXSeq's own model, which does not prove that none exists. These tools answer the
same or a nearby question. The descriptions come from their documentation and
source. We have not confirmed their exon-usage results against R.

| Tool | What it offers |
| --- | --- |
| [edger-official](https://github.com/SmythLab/edger-official) | From the edgeR authors; `diffSplice` for exon and transcript usage with replicates. Needs Python 3.13 or newer. |
| [edgePython](https://github.com/pachterlab/edgePython) | An edgeR port with `diff_splice`. |
| [pylimma](https://github.com/john-mulvey/pylimma) | A limma port with `diff_splice` and a splicing plot. The separate package python-limma uses the same import name, so do not install both. |
| [SplAdder](https://github.com/ratschlab/spladder) | Finds splicing events from BAM files and tests them between two groups. It tests events, not annotated exon bins. |
| [PyDESeq2](https://github.com/scverse/PyDESeq2) | Differential expression. It has no exon-usage test. |

The edgeR and limma tests are different methods and give related but not
identical calls. In a small check in R on 150 Pasilla genes at FDR 0.05, DEXSeq
called 6 bins and edgeR's `diffSplice` 4, all 4 shared. Exonara is meant for
people who need to repeat or continue a DEXSeq analysis. For a new analysis
without that need, the edgeR and limma tests are much faster and worth trying
first.
