# Exonara

Native Python differential exon usage from prepared exon counts.

**Research release candidate · 0.1.0rc2 · Python 3.11+ · no independent statistical review**

Exonara implements the two-condition exon-versus-other-exons negative-binomial
likelihood-ratio analysis used by DEXSeq. Each exon is compared with the summed
counts of the remaining exons in its gene, with a separate effect for every
sample. This distinguishes differential exon usage from changes in total gene
expression.

The supported end-to-end path estimates median-ratio size factors, exon
dispersions using a Cox–Reid correction, a **mean dispersion trend** and
log-dispersion shrinkage, then tests the condition-by-exon interaction and applies
Benjamini–Hochberg adjustment. Normal use requires no R runtime.

## What works and what is missing

Exonara is an independent port. It is not made or endorsed by the authors of
DEXSeq. It follows **DEXSeq 1.58.0** (Bioconductor 3.23) and is not a replacement
for it. It works for two groups, prepared counts and exons with enough reads in
every sample. The main limits are:

- **Complete isoform switches are not reported.** Exons or transcripts with no
  reads in one group, or with low fitted means, are returned as missing. In human
  transcript data, 0.1.0rc2 gave no result for 6% to 44% of the rows that DEXSeq
  tested. In one comparison of 3 against 3 samples, 15 of the 17 DEXSeq calls it
  missed were such rows. On the full Pasilla data, applying Exonara's rules in R
  (not a run of Exonara) left out 23% of the exons and found 196 of DEXSeq's 233
  calls at FDR 0.1.
- **Results for the other exons shift too.** Exons with no reads in one
  group, and genes with no reads in one sample, do not count towards the shared
  dispersion trend. In the same human data nearly every remaining dispersion
  differed from DEXSeq with a mean trend: by at most 3% in six comparisons and up
  to 41% in the one with a light count filter. See the
  [measured numbers](https://github.com/PyRverse/exonara/blob/main/docs/support-matrix.md#bins-returned-as-missing).
- **False positives in small studies.** With about 3 against 3 samples or fewer,
  an adjusted p-value below 0.05 is not a reliable 5% false discovery rate. In a
  pilot of 50 simulated 3 against 3 data sets without any real difference, Exonara
  made at least one false call in 21 and DEXSeq in 19. See
  [small studies](https://github.com/PyRverse/exonara/blob/main/docs/support-matrix.md#small-studies).
- **Missing features:** DEXSeq's default dispersion trend, covariates and paired
  designs, more than two groups, independent filtering, DEXSeq's fold changes,
  gene-level q-values, file readers and plots.
- **Speed:** exons are fitted one at a time, so it suits a few thousand exons.

[Coming from DEXSeq in R](https://github.com/PyRverse/exonara/blob/main/docs/coming-from-r.md)
lists every DEXSeq function and its counterpart.
[How results are judged against R](https://github.com/PyRverse/exonara/blob/main/docs/acceptance.md)
gives the rules for comparisons.

## Install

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
counts = pd.DataFrame(rng.negative_binomial(20, 20 / (20 + mean)), index=names, columns=samples)
gene_ids = pd.Series([name.split(":")[0] for name in names], index=names)

result = test_deu(counts, gene_ids, condition)
print(result.table.sort_values("pvalue").head(10))
```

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
# condition contains numeric 0 (reference) and 1 (comparison).
result = test_deu(counts, gene_ids, condition)
result.table.to_csv("exon_usage_results.csv")
print(result.diagnostics)
```

Supply raw, nonnegative integer counts and a complete exon-to-gene map. Sample
and exon metadata are aligned by identifiers. Automatic dispersion estimation
requires at least six biological samples total, with at least two in each
condition. Smaller replicated designs require an explicitly supplied prior
variance or scientifically justified dispersions. See the
[support matrix](https://github.com/PyRverse/exonara/blob/main/docs/support-matrix.md) before interpreting results.
Supplied dispersions must be finite and between `1e-8` and
`max(10, 2 * number_of_samples)`, inclusive.

`result.table` includes raw, trend, and final dispersion, LRT statistic, p-value,
adjusted p-value, and a per-exon status. `log2_usage_odds_ratio` measures the change
in this-exon/other-exon odds; it is **not DEXSeq's separate
`estimateExonFoldChanges` output**. Unsupported or failed fits have missing test
results and an explicit status.

## Evidence and limits

All references were generated by **R 4.6.1, DEXSeq 1.58.0, and DESeq2 1.52.0**.
The evidence for this release candidate is summarized in
[docs/release-0.1.0rc2.md](https://github.com/PyRverse/exonara/blob/main/docs/release-0.1.0rc2.md):

- a synthetic fixture with 72 tested exons and two non-testable bins, compared
  with fixed and estimated dispersions
  ([report](https://github.com/PyRverse/exonara/blob/main/reference/comparison-report.json));
- sparse boundaries and failed fits
  ([validation](https://github.com/PyRverse/exonara/blob/main/docs/validation.md#sparse-boundaries));
- a 48-replicate dispersion stress study with empirical FDP and power and a
  residual-df boundary regression ([simulation](https://github.com/PyRverse/exonara/blob/main/reference/simulation/README.md));
- the four-library Pasilla exon-bin benchmark
  ([report](https://github.com/PyRverse/exonara/blob/main/reference/pasilla/report.md), [JSON](https://github.com/PyRverse/exonara/blob/main/reference/pasilla/report.json)).

Estimated dispersions can differ from DEXSeq by more than the frozen budgets;
both the simulation and Pasilla gates fail and are kept as
[known limitations](https://github.com/PyRverse/exonara/blob/main/docs/support-matrix.md#known-limitations). No BH decision
at 0.05 changed in those comparisons.

This is a limited implementation of DEXSeq's statistical workflow, not a complete
replacement for DEXSeq. The initial release supports the upstream
`fitType="mean"` option; it does not reproduce the default parametric/local trend,
arbitrary design formulas, read counting, annotation flattening, independent
filtering, or Cook's-distance filtering. Sparse boundary cases are explicitly
excluded. Agreement in these comparisons does not establish general scientific
equivalence or clinical suitability.

## Attribution

Please cite the original method: Anders, Reyes, and Huber (2012),
[Detecting differential usage of exons from RNA-seq data](https://doi.org/10.1101/gr.133744.111),
and Love, Huber, and Anders (2014),
[Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2](https://doi.org/10.1186/s13059-014-0550-8).

Exonara is an independent PyRverse implementation. It is not endorsed by or
affiliated with the original authors or Bioconductor. Algorithm adaptations and
source revisions are documented in [PROVENANCE.md](https://github.com/PyRverse/exonara/blob/main/PROVENANCE.md).
Distributed under [GPL-3.0-or-later](https://github.com/PyRverse/exonara/blob/main/LICENSE); see [NOTICE](https://github.com/PyRverse/exonara/blob/main/NOTICE).
