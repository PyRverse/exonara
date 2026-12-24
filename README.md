# Exonara

Native Python differential exon usage, from count files to the gene figure.

**Research software · version 0.2.0rc1, a release candidate · Python 3.11+ · no independent
statistical review**

Exonara finds exons that are used more or less in one group of RNA-seq samples than in
another, apart from changes of the whole gene. It is an independent port of DEXSeq 1.58.0 with
the same defaults: each exon is compared with the rest of its gene by a negative-binomial
likelihood-ratio test. It also makes the counting bins from a gene annotation, reads count
files, and gives DEXSeq's fold changes, gene q-values and gene figure. It needs no R.

**Everything on this page needs 0.2.0rc1.** The older version, 0.1.0rc2, has
[its own page](https://pypi.org/project/exonara/0.1.0rc2/). It has only two conditions, leaves out exons without reads in one group, and has no fold changes, file readers
or figures.

## Read this before using it on a small study

**With five samples per group or fewer, an adjusted p-value below 0.05 is not a reliable 5%
false discovery rate.** We split normal human skin samples into two random groups, where every call
is false and at most 5% of the splits should have one:

| Tested | 3 against 3 samples | 5 against 5 samples |
| --- | --- | --- |
| 1,000 random genes, 100 splits each | 83% of the splits had a false call, up to 938 | 57%, up to 599 |
| All 9,591 usable genes, 10 splits each | 10 of 10, up to 4,436 | 9 of 10, up to 2,383 |

In simulated data with 600 bins it was 30% and 23%; the skin data give the same with 600 bins.
The main cause is the test itself: each bin's dispersion is estimated from a few samples and
then used as if it were known ([study](https://github.com/PyRverse/exonara/blob/main/reference/null-cause/report-2026-12-24.md)).
DEXSeq does the same; it was not run on all genes.
Treat calls from small studies as candidates to confirm. See
[small studies](https://github.com/PyRverse/exonara/blob/main/docs/support-matrix.md#small-studies) for the numbers and for what
helps.

## What is missing

- read counting: use `dexseq_count.py` or featureCounts;
- DEXSeq's local dispersion trend: if the usual trend fails, the mean trend is used, with a
  warning;
- fold changes along a numeric variable, interactions between covariates, and formulas;
- DEXSeq's MA plot, dispersion plot and HTML report.

Exons without reads in one group are
[treated differently on purpose](https://github.com/PyRverse/exonara/blob/main/docs/acceptance.md#differences-on-purpose):
their fold change is infinite or missing, where DEXSeq gives an arbitrary number.

## Install

```sh
python -m pip install "exonara[plot]==0.2.0rc1"
```

The `plot` extra adds matplotlib, which only the figures need.

## First example

This example simulates 100 genes with four exons each. In the first 10 genes,
one exon is used three times as often in the comparison condition.

```python
import numpy as np
import pandas as pd
from exonara import test_deu

rng = np.random.default_rng(1)
samples = [f"s{i}" for i in range(6)]
condition = pd.Series([0, 0, 0, 1, 1, 1], index=samples)
mean = np.repeat(rng.uniform(100, 1000, size=(400, 1)), 6, axis=1)
mean[0:40:4, 3:] *= 3
names = [f"gene{i // 4}:E{i % 4 + 1}" for i in range(400)]
size = 1 / (0.02 + 5 / mean)  # weakly used exons vary more
values = rng.negative_binomial(size, size / (size + mean))
counts = pd.DataFrame(values, index=names, columns=samples)
gene_ids = pd.Series([name.split(":")[0] for name in names], index=names)

result = test_deu(counts, gene_ids, condition)
columns = ["exon_base_mean", "log2_fold_change", "pvalue", "padj", "status"]
print(result.table.sort_values("pvalue")[columns].head(10))
print(result.gene_qvalues.head(10))
```

`padj` is missing for exons whose mean count is too low for independent filtering. `status` marks
[results that need care](https://github.com/PyRverse/exonara/blob/main/docs/support-matrix.md#status-of-tested-bins).

## From count files to a figure

```python
import pandas as pd
from exonara import flatten_annotation, plot_deu, read_htseq, test_deu

flatten_annotation("genes.gtf", "flat.gff")  # bins to count reads in
# ... count reads with dexseq_count.py, one file per sample ...
samples = pd.read_csv("samples.csv", index_col="sample")
exons = read_htseq({name: f"counts/{name}.txt" for name in samples.index}, "flat.gff")
result = test_deu(exons.counts, exons.gene_ids, samples["condition"], reference="control")
plot_deu(result, "gene04", exons.annotation).savefig("gene04.png")
```

The [tutorial](https://github.com/PyRverse/exonara/blob/main/docs/tutorial.md) explains each
step and has small files to try it on.

For your own tables, pass raw integer counts (exons in rows, samples in columns), the gene of each
exon and the condition of each sample. They are matched by name. `covariates` takes a sample
table with a batch, donor or age.

## Evidence

Limits were written down before each comparison, and failed ones stay in the reports.

- **Test.** On [Pasilla](https://github.com/PyRverse/exonara/blob/main/reference/core/pasilla-report.md), [eight synthetic
  sets](https://github.com/PyRverse/exonara/blob/main/reference/core/report.md) and [two more real data
  sets](https://github.com/PyRverse/exonara/blob/main/reference/real/report-2026-12-23.md), Exonara and DEXSeq 1.58.0 make the same
  exon and gene calls. The largest has 418,621 tested bins, where Exonara took 15 minutes and DEXSeq 115.
- **DEXSeq 1.60.0** (Bioconductor 3.24) [gives the same
  calls](https://github.com/PyRverse/exonara/blob/main/reference/bioc-3.24/report-2026-12-23.md)
  on Pasilla, the synthetic sets and one of the two others. It was not run on the largest set.
- **Counting bins.** Identical to DEXSeq's script on the full human annotations of Ensembl 116 and
  GENCODE 50.
- **Known failures.** Bins whose fit needs a second optimizer can get another statistic. Some
  limits for fold changes fail, mostly on purpose or because DEXSeq stops its fits early.
  [All differences](https://github.com/PyRverse/exonara/blob/main/docs/acceptance.md#real-differences-without-an-explanation-in-rs-noise) are listed.

Agreement with R does not establish error control, general scientific equivalence or clinical
suitability.

## Documentation

- [Tutorial](https://github.com/PyRverse/exonara/blob/main/docs/tutorial.md): from a GTF file to the figure.
- [Coming from DEXSeq in R](https://github.com/PyRverse/exonara/blob/main/docs/coming-from-r.md): every DEXSeq function and its counterpart.
- [Supported behavior and limits](https://github.com/PyRverse/exonara/blob/main/docs/support-matrix.md).
- [How results are judged against R](https://github.com/PyRverse/exonara/blob/main/docs/acceptance.md), with every known difference.
- [Release page for 0.2.0rc1](https://github.com/PyRverse/exonara/blob/main/docs/release-0.2.0rc1.md) and
  [changelog](https://github.com/PyRverse/exonara/blob/main/CHANGELOG.md).
- [Contributing](https://github.com/PyRverse/exonara/blob/main/CONTRIBUTING.md), with the tests to run on a checkout.

## Attribution

Please cite the original method: Anders, Reyes, and Huber (2012),
[Detecting differential usage of exons from RNA-seq data](https://doi.org/10.1101/gr.133744.111),
and Love, Huber, and Anders (2014),
[Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2](https://doi.org/10.1186/s13059-014-0550-8).

Exonara is an independent PyRverse implementation. It is not endorsed by or
affiliated with the original authors or Bioconductor. Algorithm adaptations and
source revisions are documented in [PROVENANCE.md](https://github.com/PyRverse/exonara/blob/main/PROVENANCE.md).
Distributed under [GPL-3.0-or-later](https://github.com/PyRverse/exonara/blob/main/LICENSE); see [NOTICE](https://github.com/PyRverse/exonara/blob/main/NOTICE).
