# Exonara

Native Python differential exon usage, from count files to the gene figure.

**Research software · development version 0.2.0.dev0 · Python 3.11+ · no independent statistical review**

Exonara tests for differential exon usage with the negative-binomial
likelihood-ratio analysis of DEXSeq. Each exon is compared with the summed counts of
the remaining exons in its gene, with a separate effect for every sample. This
distinguishes differential exon usage from changes in total gene expression.

It estimates median-ratio size factors and exon dispersions with a Cox–Reid correction,
a dispersion trend and shrinkage, tests the interaction of condition and exon, and
applies independent filtering and Benjamini–Hochberg adjustment, all with DEXSeq's
default settings. It also makes the counting bins from a gene annotation, reads count files
and gives DEXSeq's exon fold changes and gene figure. No R is needed to use it.

**This page describes the development version.** The published 0.1.0rc2 is older. It
has only two conditions and the mean trend, does no independent filtering, leaves out
exons with no reads in one group and has no fold changes, file readers or figures. The
[changelog](https://github.com/PyRverse/exonara/blob/main/CHANGELOG.md) lists what
changed.

## What works and what is missing

Exonara is an independent port. It is not made or endorsed by the authors of
DEXSeq. It follows **DEXSeq 1.58.0** (Bioconductor 3.23).

- **Same calls on the data compared so far.** On the full Pasilla table of 70,463 bins
  and 7 samples it tests the same 52,319 bins as DEXSeq with its defaults and makes the
  same 233 exon and 157 gene calls at FDR 0.1. See the
  [report](https://github.com/PyRverse/exonara/blob/main/reference/core/pasilla-report.md).
- **Designs:** two or more groups, and covariates such as batch, donor or age. Numeric
  covariates are scaled automatically.
- **Fold changes.** `log2_fold_change` is DEXSeq's exon fold change. In Pasilla genes with
  reads in every tested bin and group (35,211 of the 52,319 tested bins) it is within 5e-7
  of DEXSeq's own code run to convergence, and within 0.015 of DEXSeq as released, which
  stops its fits early. **The other 17,108 bins differ on purpose**, by up to 1.3 log2
  units, or are infinite or missing where DEXSeq gives a number. They are in genes with an
  exon that has no reads in one group. See
  [the details](https://github.com/PyRverse/exonara/blob/main/docs/acceptance.md#fold-changes).
- **Files and figures.** Flattened annotation from a GTF file, readers for
  `dexseq_count.py`, HTSeq and featureCounts, and `plot_deu`, the counterpart of
  `plotDEXSeq`. The [tutorial](https://github.com/PyRverse/exonara/blob/main/docs/tutorial.md)
  goes through all steps.
- **Complete switches are tested.** An exon with no reads in one group gets a result
  and the status `zero_group`. Read
  [what such a result means](https://github.com/PyRverse/exonara/blob/main/docs/support-matrix.md#status-of-tested-bins)
  before using it.
- **False positives in small studies.** With 5 against 5 samples or fewer, an adjusted
  p-value below 0.05 is not a reliable 5% false discovery rate. In simulated data without
  any real difference, 30% of the 2 against 2 and 3 against 3 studies and 23% of the 5
  against 5 studies had at least one false call, instead of 5%. DEXSeq does the same. See
  [small studies](https://github.com/PyRverse/exonara/blob/main/docs/support-matrix.md#small-studies).
- **Missing:** read counting, DEXSeq's local dispersion trend, its HTML report and MA plot,
  and fold changes along a numeric variable.

[Coming from DEXSeq in R](https://github.com/PyRverse/exonara/blob/main/docs/coming-from-r.md)
lists every DEXSeq function and its counterpart.
[How results are judged against R](https://github.com/PyRverse/exonara/blob/main/docs/acceptance.md)
gives the rules for comparisons and every known difference.

## Install

The examples on this page need the development version:

```sh
python -m pip install "exonara[plot] @ git+https://github.com/PyRverse/exonara"
```

The `plot` extra adds matplotlib, which only the figures need.

The older release on PyPI has fewer features, and its
[own page](https://pypi.org/project/exonara/0.1.0rc2/) describes it:

```sh
python -m pip install exonara==0.1.0rc2
```

## Quickstart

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

## Test a checkout

```sh
python -m pip install -e '.[dev]'
python examples/quickstart.py
python -m pytest
```

To test a built wheel and source archive in clean environments, as CI does:

```sh
python -m build
bash scripts/check_distributions.sh
```

For your own prepared tables:

```python
import pandas as pd
from exonara import test_deu

# Rows are uniquely identified counting bins; columns are biological samples.
counts = pd.read_csv("exon_counts.csv", index_col="feature_id")
gene_ids = pd.read_csv("gene_map.csv", index_col="feature_id")["gene_id"]
condition = pd.read_csv("samples.csv", index_col="sample_id")["condition"]
result = test_deu(counts, gene_ids, condition, reference="control")
result.table.to_csv("exon_usage_results.csv")
print(result.diagnostics)
```

Supply raw, nonnegative integer counts and a complete exon-to-gene map. Sample
and exon metadata are aligned by identifiers. Each condition needs at least two
biological samples.

**Conditions.** Text and categories may name two or more groups. The reference is the
first category, or the first name in sorted order, unless you set `reference`. Numbers
must be 0 (reference) and 1.

**Covariates.** Pass a sample table to allow other variables their own effect on every
exon. This is DEXSeq's `~ sample + exon + batch:exon + age:exon + condition:exon` against
the same model without `condition:exon`:

```python
samples = pd.read_csv("samples.csv", index_col="sample_id", dtype={"batch": str})
covariates = samples[["batch", "age"]]
result = test_deu(counts, gene_ids, samples["condition"], covariates=covariates)
```

Numeric columns enter as numbers and all others as groups, so store batches and donors
as text. A variable that cannot be separated from the condition is an error that names it.

**Results.** `result.table` has the exon fold change `log2_fold_change`, the raw, trend and final dispersion, LRT statistic,
p-value, adjusted p-value and a status for every exon. `result.gene_qvalues` has one
q-value per gene. `result.diagnostics` shows the reference group, the trend used, the
filter threshold and how often each status occurs. A p-value without an adjusted p-value
means that independent filtering left the exon out for its low mean count.

`log2_fold_change` is what DEXSeq's `estimateExonFoldChanges` gives: the change in the use of
an exon relative to the whole gene. `estimate_fold_changes(result)` gives the usage in each
group, other reference groups and other variables. `log2_usage_odds_ratio` is a **different
quantity**, the change in the odds of this exon against the sum of the others, and can have
the opposite sign.

For the settings of 0.1.0rc2 use `fit_type="mean", independent_filtering=False`. See the
[support matrix](https://github.com/PyRverse/exonara/blob/main/docs/support-matrix.md) before interpreting results.

## Evidence and limits

All references were generated by **R 4.6.1, DEXSeq 1.58.0, and DESeq2 1.52.0**.
Limits were written down before each comparison.

- [Eight synthetic data sets](https://github.com/PyRverse/exonara/blob/main/reference/core/report.md)
  and [the full Pasilla table](https://github.com/PyRverse/exonara/blob/main/reference/core/pasilla-report.md)
  compare the current code with DEXSeq's defaults and with its mean trend
  ([protocol](https://github.com/PyRverse/exonara/blob/main/docs/core-protocol.md)).
- [Fold changes](https://github.com/PyRverse/exonara/blob/main/reference/fold_changes/report.md),
  with [some failed limits](https://github.com/PyRverse/exonara/blob/main/docs/acceptance.md#fold-changes),
  counting bins and readers
  ([protocol](https://github.com/PyRverse/exonara/blob/main/docs/output-protocol.md)).
- The [older comparisons](https://github.com/PyRverse/exonara/blob/main/docs/validation.md)
  of 0.1.0rc2 are archived with their failures and were repeated with the current code.
  Some dispersion limits still fail; see the
  [known limitations](https://github.com/PyRverse/exonara/blob/main/docs/support-matrix.md#known-limitations).

Agreement with R does not establish error control, general scientific equivalence or
clinical suitability.

## Attribution

Please cite the original method: Anders, Reyes, and Huber (2012),
[Detecting differential usage of exons from RNA-seq data](https://doi.org/10.1101/gr.133744.111),
and Love, Huber, and Anders (2014),
[Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2](https://doi.org/10.1186/s13059-014-0550-8).

Exonara is an independent PyRverse implementation. It is not endorsed by or
affiliated with the original authors or Bioconductor. Algorithm adaptations and
source revisions are documented in [PROVENANCE.md](https://github.com/PyRverse/exonara/blob/main/PROVENANCE.md).
Distributed under [GPL-3.0-or-later](https://github.com/PyRverse/exonara/blob/main/LICENSE); see [NOTICE](https://github.com/PyRverse/exonara/blob/main/NOTICE).
