from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from exonara import test_deu


def test_small_design_needs_an_explicit_prior():
    root = Path(__file__).parents[1] / "reference/fixtures"
    frame = pd.read_csv(root / "counts.csv", index_col="feature_id")
    genes = frame.pop("gene_id")
    counts = frame.iloc[:, [0, 1, 3, 4]]
    condition = pd.Series([0, 0, 1, 1], index=counts.columns)
    with pytest.raises(ValueError, match="prior_variance"):
        test_deu(counts, genes, condition)
    result = test_deu(counts, genes, condition, prior_variance=0.25)
    assert result.diagnostics["residual_df"] == 2
    assert result.diagnostics["prior_variance"] == 0.25
    valid = result.table.status == "ok"
    assert valid.any() and np.isfinite(result.table.padj[valid]).all()
    assert result.table.padj[~valid].isna().all()
