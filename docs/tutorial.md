# From count files to a gene figure

This tutorial follows the DEXSeq vignette with Exonara: annotation, count files, test,
fold changes, gene q-values and figure. It uses the small **simulated** files in
[examples/tutorial](../examples/tutorial): a GTF file with 80 genes, count files of
4 control and 4 treated samples, and a sample table. In genes 1 to 10 one exon is used less
after treatment. No other gene changes its exon usage between the groups.

This tutorial needs 0.2.0rc1, which is not on PyPI yet. Install Exonara with its plotting extra, get the repository and start Python in the
tutorial folder:

```sh
python -m pip install "exonara[plot] @ git+https://github.com/PyRverse/exonara"
git clone https://github.com/PyRverse/exonara
cd exonara/examples/tutorial
```

## 1. Make the counting bins

An exon can have different ends in different transcripts. DEXSeq therefore cuts the exons of
a gene into counting bins. `flatten_annotation` does this for a GTF file from Ensembl or
GENCODE and gives the same bins as DEXSeq's `dexseq_prepare_annotation.py`:

```python
from exonara import flatten_annotation

bins = flatten_annotation("genes.gtf", "flat.gff")
print(bins.head())
```

The same from the command line is `python -m exonara.annotation genes.gtf flat.gff`.

**Overlapping genes.** If exons of two genes on the same strand overlap, the genes are
joined, as DEXSeq's script does by default. Here that happens twice:

```python
joined = bins[bins.gene_id.str.contains("+", regex=False)]
print(joined.gene_id.unique())
```

A change in the expression of only one of the joined genes looks like a change in exon
usage. We will see this below. With `aggregate=False` the genes stay apart, and bins that
belong to both are dropped.

## 2. Count the reads

Exonara does not count reads. Use one of these tools with `flat.gff`:

```sh
# HTSeq, with the script that comes with DEXSeq; one file per sample
python dexseq_count.py -p yes -r pos -s no -f bam flat.gff control1.bam control1.txt

# or featureCounts, one table for all samples
featureCounts -f -O -p --countReadPairs -s 0 -F GTF -t exonic_part -g gene_id \
    -a flat.gff -o exons.txt control1.bam treated1.bam
```

Set the options for paired reads and strand to those of your library.

## 3. Read the count files

```python
import pandas as pd
from exonara import read_htseq

samples = pd.read_csv("samples.csv", index_col="sample")
files = {sample: f"counts/{sample}.txt" for sample in samples.index}
exons = read_htseq(files, "flat.gff")
print(exons.counts.head())
print(exons.special)
```

`exons.counts` has one row per bin, named like `gene01:E001`, and `exons.gene_ids` its
gene. `exons.special` keeps the lines of the files that are not bins, such as `_ambiguous`.
Look at them: many ambiguous or empty reads point to a wrong annotation or strand setting.

Files that are truncated, or list other bins or another order, are errors. For a table of
featureCounts use `read_featurecounts("exons.txt", "flat.gff")`, which gives the same
kind of object with samples named after the BAM files.

## 4. Test for differential exon usage

```python
from exonara import test_deu

result = test_deu(exons.counts, exons.gene_ids, samples["condition"], reference="control")
print(result.diagnostics)
```

This one call does what `estimateSizeFactors`, `estimateDispersions`, `testForDEU`,
`estimateExonFoldChanges` and `DEXSeqResults` do in R, with DEXSeq's defaults. Samples are
matched by name.

## 5. Read the result table

```python
table = result.table
called = table[table["padj"] < 0.1].sort_values("pvalue")
print(called[["gene_id", "exon_base_mean", "log2_fold_change", "pvalue", "padj", "status"]])
print(table["status"].value_counts())
```

- `log2_fold_change` is DEXSeq's exon fold change, here treated against control. It says
  how much the use of the bin changed relative to the whole gene. -1 means half the use.
- `padj` is missing if a bin was not tested or its counts are too low for independent
  filtering.
- `status` marks results that need care. The [support matrix](support-matrix.md) explains
  each value.

The table also has `log2_usage_odds_ratio`. This is a **different quantity**, the change in
the odds of this bin against the sum of the others. It can even have the opposite sign.
Report `log2_fold_change` if you want what DEXSeq shows.

In genes 1 to 10 a second bin is sometimes called too, because usage is relative: when one
exon takes a smaller share, the others take a larger one.

The called bins also include several in the joined genes, although no exon there changes its
usage. `gene42` and `gene60` were simulated with a higher expression after treatment, and
their partners were not:

```python
print(called[called["gene_id"].str.contains("+", regex=False)]["gene_id"].value_counts())
```

## 6. Usage per group and other comparisons

```python
from exonara import estimate_fold_changes

changes = estimate_fold_changes(result)
print(changes.loc[called.index[:5]])
turned = estimate_fold_changes(result, reference="treated")
```

The `usage_*` columns are DEXSeq's exon usage coefficients, on its variance-stabilized
scale. With more than two groups, `reference` chooses the group in the denominator. To look
at another variable, pass it as in `estimate_fold_changes(result, samples["batch"])`.

A bin without any read in one group has an infinite fold change. If no other bin of its gene
is left to compare with, a bin has none at all. Look at the counts of such bins, which have
the status `zero_group`.

## 7. Which genes are affected?

A gene has many bins, so the adjusted p-values of its bins do not control errors for genes.
Use the gene q-values, DEXSeq's `perGeneQValue`:

```python
genes = result.gene_qvalues.sort_values()
print(genes[genes < 0.1])
```

## 8. Draw a gene

```python
from exonara import plot_deu

figure = plot_deu(result, "gene04", exons.annotation, transcripts=True)
figure.savefig("gene04.png", dpi=150)
```

![Fitted expression of gene04 in both groups, with the called bins shaded and the gene
model and two transcripts below](images/tutorial-gene04.png)

Each bin has a column of equal width. Below, the bins are drawn at their place in the
genome, and the called ones are colored. The value axis has DEXSeq's
variance-stabilized scale and is labelled with counts.

`show` chooses the panels. `"usage"` removes changes of the whole gene, and `"counts"` shows
each sample, which is the best way to see whether a single sample drives a result:

```python
figure = plot_deu(result, "gene04", exons.annotation, show=["usage", "counts"])
figure.savefig("gene04-counts.pdf")
```

## 9. Allow for a batch

The samples come from two batches. Give the batch its own effect on every exon, as
`~ sample + exon + batch:exon + condition:exon` does in R:

```python
adjusted = test_deu(
    exons.counts,
    exons.gene_ids,
    samples["condition"],
    reference="control",
    covariates=samples[["batch"]],
)
print((adjusted.table["padj"] < 0.1).sum(), "bins instead of", len(called))
```

As in DEXSeq, the batch enters the test but not the fold changes.

## 10. Save the results

```python
output = exons.annotation.drop(columns="gene_id").join(adjusted.table)
output["gene_qvalue"] = output["gene_id"].map(adjusted.gene_qvalues)
output.to_csv("exon_usage.csv")
```

With five samples per group or fewer, as here, do not read an adjusted p-value of 0.05 as a 5% false
discovery rate. See [small studies](support-matrix.md#small-studies).
