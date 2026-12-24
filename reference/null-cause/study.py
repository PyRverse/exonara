"""Shared steps of the null-cause study. See README.md in this folder."""

import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "null-real"))
from run import load, split  # noqa: E402,F401  (null-real's table reader and splits)

from exonara import test_deu  # noqa: E402

LOWEST, HIGHEST = 1e-8, 10.0


def fit(counts, genes, condition, **options):
    """Exonara's test, with warnings counted instead of shown."""
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        result = test_deu(counts, genes.reindex(counts.index), condition, **options)
    return result, len(caught)


def summary(result, caught=0, keep_bins=True):
    """One row of measures for a result."""
    table = result.table
    p = table.pvalue
    row = {
        "trend": result.diagnostics["dispersion_fit"],
        "warnings": caught,
        "tested": int(p.notna().sum()),
        "p_below_05": int((p < 0.05).sum()),
        "p_below_1e3": int((p < 1e-3).sum()),
        "p_below_1e4": int((p < 1e-4).sum()),
        "p_below_1e5": int((p < 1e-5).sum()),
        "calls_05": int((table.padj < 0.05).sum()),
        "calls_10": int((table.padj < 0.1).sum()),
        "genes_05": int((result.gene_qvalues < 0.05).sum()),
    }
    if keep_bins:
        row["bins_05"] = " ".join(table.index[table.padj < 0.05])
    return row


def usage(counts, genes, least=50):
    """Log share of the gene for bins with a mean above ``least``, centred by bin."""
    totals = counts.groupby(genes.reindex(counts.index)).transform("sum")
    values = np.log((counts + 1) / (totals + 5))
    values = values[counts.mean(axis=1) > least]
    return values.sub(values.mean(axis=1), axis=0)


def factors(values, k, condition=None):
    """First k right singular vectors, after removing the group means if a condition is given."""
    if condition is not None:
        groups = condition.reindex(values.columns)
        means = values.T.groupby(groups.to_numpy()).transform("mean").T
        values = values - means
    _, _, vectors = np.linalg.svd(values.to_numpy(), full_matrices=False)
    names = [f"factor{i + 1}" for i in range(k)]
    return pd.DataFrame(vectors[:k].T, index=values.columns, columns=names)


def supplied(values, index):
    """Dispersions in the allowed range, one for every bin."""
    return values.reindex(index).fillna(1.0).clip(LOWEST, HIGHEST)


def wilson(found, total, z=1.959964):
    """95% Wilson interval of a share."""
    if total == 0:
        return np.nan, np.nan
    share = found / total
    middle = (share + z * z / (2 * total)) / (1 + z * z / total)
    half = z * np.sqrt(share * (1 - share) / total + z * z / (4 * total**2)) / (1 + z * z / total)
    return max(middle - half, 0.0), min(middle + half, 1.0)
