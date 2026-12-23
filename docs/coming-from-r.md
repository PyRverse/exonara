# Coming from DEXSeq in R

This page compares Exonara 0.2.0rc1, which is not on PyPI yet, with DEXSeq 1.58.0. In 0.1.0rc2 most
of the functions below are missing; see the [changelog](../CHANGELOG.md). The function list is the
`NAMESPACE` file of DEXSeq 1.58.0. The [tutorial](tutorial.md) goes through a whole analysis.

- **supported**: does the same job within the documented limits.
- **different**: the job is done another way in Python.
- **partial**: only some of the options or cases work.
- **missing**: not available in Exonara.

## Every exported function

| DEXSeq | Exonara | Status |
| --- | --- | --- |
| `DEXSeq` | `test_deu(counts, gene_ids, condition)`, without formulas | partial |
| `DEXSeqDataSet` | A count DataFrame and labelled Series for genes and condition; no dataset object | different |
| `DEXSeqDataSetFromHTSeq` | `read_htseq(files, annotation)`; files in another order are an error | supported |
| `DEXSeqDataSetFromSE` | None | missing |
| `estimateSizeFactors` | `estimate_size_factors(counts)`; no `locfunc` or `geoMeans` | partial |
| `estimateDispersions` | Inside `test_deu`; parametric and mean trend, no local trend or `glmGamPoi` | partial |
| `testForDEU` | Inside `test_deu`; always tests the condition effect, no `glmGamPoi` | partial |
| `estimateExonFoldChanges` | `log2_fold_change` in `result.table`, and `estimate_fold_changes(result, by, reference=...)`; no numeric variables | partial |
| `DEXSeqResults` | `result.table`, with independent filtering, and `result.counts`; ranges and transcripts stay in the annotation table | partial |
| `perGeneQValue` | `result.gene_qvalues`; exact method only | supported |
| `plotDEXSeq` | `plot_deu(result, gene, annotation)`; no `transcriptDb` or `additionalAnnotation` | partial |
| `plotMA` | None | missing |
| `DEXSeqHTML` | None | missing |
| `counts` | Your own count DataFrame | different |
| `featureCounts` | Your own count DataFrame; divide by `result.size_factors` to normalize | different |
| `featureIDs`, `exonIDs` | `result.table.index` | different |
| `geneIDs`, `groupIDs` | `result.table["gene_id"]` | different |
| `featureIDs<-`, `exonIDs<-` | Change the index of `counts` and `gene_ids` before the test | different |
| `geneIDs<-`, `groupIDs<-` | Change the `gene_ids` Series before the test | different |
| `sampleAnnotation` | Your own sample table; pass its columns as `condition` and `covariates` | different |
| `colData<-`, `$<-` | Change your own sample table | different |
| `[` | Select rows of `result.table`; see the warning below | different |
| `findOverlaps`, `subsetByOverlaps` | None; Exonara stores no genomic positions | missing |

DEXSeq also exports the classes `DEXSeqDataSet` and `DEXSeqResults`. The nearest
counterparts are the input tables and `DEUResult`. `plotDispEsts` and
`sizeFactors<-` come from DESeq2 and BiocGenerics. The first is missing. For the
second, pass `size_factors` to `test_deu`.

The R package also ships two Python scripts. `flatten_annotation` or
`python -m exonara.annotation` replaces `dexseq_prepare_annotation.py`, with
`aggregate=False` for `-r no`. Exonara has no counterpart for `dexseq_count.py`; use that
script or featureCounts. `read_featurecounts` does the job of
`DEXSeqDataSetFromFeatureCounts`, a script outside DEXSeq.

**Select genes after the test, not before.** A `DEXSeqDataSet` keeps the counts
of the other exons when you subset it. Exonara adds them up from the rows you
pass, so removing some exons of a gene changes the results of the rest. Removing
genes changes the size factors, the shared trend and the adjusted p-values.

## A minimal translation

```r
dxd <- DEXSeqDataSet(counts, samples, ~ sample + exon + batch:exon + condition:exon,
                     featureID, groupID)
dxd <- estimateSizeFactors(dxd)
dxd <- estimateDispersions(dxd, formula = ~ sample + exon + batch:exon + condition:exon)
dxd <- testForDEU(dxd, reducedModel = ~ sample + exon + batch:exon,
                  fullModel = ~ sample + exon + batch:exon + condition:exon)
dxd <- estimateExonFoldChanges(dxd, fitExpToVar = "condition", denominator = "control")
dxr <- DEXSeqResults(dxd)
q <- perGeneQValue(dxr)
plotDEXSeq(dxr, "geneA", displayTranscripts = TRUE, norCounts = TRUE, legend = TRUE)
```

```python
result = test_deu(
    counts, gene_ids, samples["condition"], reference="control", covariates=samples[["batch"]]
)
result.table
result.gene_qvalues
plot_deu(result, "geneA", annotation, transcripts=True, show=["expression", "counts"])
```

Leave out `covariates` for the plain two-group design. For `fitType = "mean"` and
`independentFiltering = FALSE` use `fit_type="mean"` and `independent_filtering=False`.

**A numeric batch is a number.** As in R, a column of 1, 2, 3 enters as a slope, not as
three groups. Store batches and donors as text or categories.

**Numeric covariates are scaled for you.** Exonara does what `scale()` does in R. To compare
with DEXSeq, scale them there too: with years or a narrow range of ages as given, DEXSeq can
stop with an error or report false changes.

## Differences in arguments and defaults

| Topic | DEXSeq 1.58.0 | Exonara |
| --- | --- | --- |
| Sample names | The sample table is used in the order given | Matched by label; a mismatch is an error that names the labels |
| Condition | Text or factor; first level is the reference | The same, or numbers 0 (reference) and 1; `reference` can name another group |
| Design | Formulas | Two or more groups, and covariates with their own effect per exon |
| Numeric covariates | Used as given; DESeq2 advises scaling | Centered and divided by their standard deviation |
| Dispersion trend | `parametric`, or `local`, `mean`, `glmGamPoi` | `parametric` or `mean` |
| Failed parametric trend | Local regression, with a message | Mean trend, with a warning |
| Small designs | Prior variance estimated by simulation | The same, from stored simulations |
| Replicates | One group may have a single sample | At least two samples in each group |
| Independent filtering | On, tuned for FDR 0.1 | The same |
| Cook's distance filter | Present, but never acted in the standard designs we checked | None |
| Parallel runs | `BPPARAM` | One process |

With five samples per group or fewer, both tools make too many false calls. See the [small-study warning](support-matrix.md#small-studies).

## Differences in the output

| DEXSeq column | Exonara column |
| --- | --- |
| `groupID` | `gene_id` |
| `featureID` | the index, exactly as in your count table |
| `exonBaseMean` | `exon_base_mean` |
| `dispersion` | `dispersion`, with `dispersion_raw`, `dispersion_trend` and `dispersion_outlier` |
| `stat`, `pvalue`, `padj` | the same names |
| `log2fold_B_A` | `log2_fold_change`, or `log2_fold_change_B` with more than two groups |
| usage per condition, named after the group | `usage_*` columns of `estimate_fold_changes(result)` |
| `countData` | `result.counts` |
| `genomicData`, `transcripts` | the table of `read_annotation` or `read_htseq(...).annotation` |
| none | `log2_usage_odds_ratio`, another quantity |
| none | `status`, a remark on results that need care, or the reason for a missing one |

**Two effect sizes.** DEXSeq's fold change compares an exon with the weighted average of
all exons of the gene. The odds ratio compares it with the sum of the other exons, which a few
strong exons dominate. The two can have opposite signs: in 2,370 of 35,211 bins of the
Pasilla data, though in none of the called ones there. Use `log2_fold_change` to
report what DEXSeq reports. With more than two
groups there is one column for each group beyond the reference, such as
`log2_usage_odds_ratio_treated`.

DEXSeq says nothing about bins with no reads in one group. Exonara marks them, because
their [effect size is not meaningful](support-matrix.md#status-of-tested-bins).

## Speed

On one core of a busy shared machine, the full Pasilla table of 70,463 bins and 7
samples took 31 and 53 s in two runs with DEXSeq's defaults, against 294 s for DEXSeq
itself. With the library type as covariate it was 42 and 72 s against 437 s. The whole
comparison, which holds the R results as well, used about 250 MB of memory; the R script
used 1.4 GB. DEXSeq was timed once. Data with many bins that need the second optimizer
are slower.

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
