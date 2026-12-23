"""Run from the repository root after installing Exonara."""

from pathlib import Path

import pandas as pd

from exonara import test_deu

root = Path(__file__).parents[1] / "reference" / "fixtures"
counts = pd.read_csv(root / "counts.csv").set_index("feature_id")
gene_ids = counts.pop("gene_id")
condition = pd.read_csv(root / "samples.csv").set_index("sample_id").condition
# These settings repeat the stored DEXSeq run. Leave both out for DEXSeq's defaults.
result = test_deu(counts, gene_ids, condition, fit_type="mean", independent_filtering=False)
print(result.table.sort_values("pvalue").head(10).to_string())
print(result.diagnostics)
