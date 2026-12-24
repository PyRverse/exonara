"""Test random splits of normal skin samples, as docs/real-data-protocol.md says.

Usage: python reference/null-real/run.py COUNTS.csv SIZE FIRST LAST OUTPUT.csv [SPLITS_DIR]

COUNTS.csv comes from data.R. One row per split and setting, or only the defaults for
all-counts.csv. SPLITS_DIR gets the sample names of each split for fit.R.
"""

import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

from exonara import test_deu


def split(samples, size, number):
    """Random samples for two groups of one size."""
    rng = np.random.default_rng(1000 * size + number)
    return list(rng.choice(sorted(samples), 2 * size, replace=False))


def two_steps(table, genes, qvalues, level=0.05):
    """Genes below the level first, then Holm's rule for the bins of each gene."""
    found = qvalues.index[qvalues < level]
    share = level * len(found) / max(len(qvalues), 1)
    chosen = table[genes.isin(found) & table.pvalue.notna()]
    p = chosen.pvalue.sort_values(kind="stable")
    owner = genes[p.index]
    left = owner.groupby(owner).transform("size") - owner.groupby(owner).cumcount()
    passed = (p * left).groupby(owner).cummax() <= share
    return list(passed.index[passed])


def remedies(counts, genes, condition, only_defaults=False):
    """Called bins and genes for the defaults and for every remedy."""

    def tested(values, **options):
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            result = test_deu(values, genes.reindex(values.index), condition, **options)
        return result, len(caught)

    def row(result, caught):
        table, q = result.table, result.gene_qvalues
        return {
            "trend": result.diagnostics["dispersion_fit"],
            "warnings": caught,
            "tested": int(table.pvalue.notna().sum()),
            "p_below_05": int((table.pvalue < 0.05).sum()),
            "calls_05": list(table.index[table.padj < 0.05]),
            "calls_10": list(table.index[table.padj < 0.1]),
            "genes_05": int((q < 0.05).sum()),
            "genes_10": int((q < 0.1).sum()),
        }

    default, caught = tested(counts)
    table, q = default.table, default.gene_qvalues
    yield "default", row(default, caught)
    if only_defaults:
        return

    def called(bins, genes_found):
        return {"calls_05": list(bins), "calls_10": None, "genes_05": genes_found}

    for level in (0.01, 0.001):
        bins = table.index[table.padj < level]
        yield f"padj below {level}", called(bins, int((q < level).sum()))
    large = (table.padj < 0.05) & (table.log2_fold_change.abs() >= 1)
    yield "padj below 0.05 and twofold", called(table.index[large], genes[large].nunique())
    yield "gene step first", called(two_steps(table, genes, q), int((q < 0.05).sum()))
    smaller = condition.value_counts().min()
    filtered = counts[(counts >= 10).sum(axis=1) >= smaller]
    yield "count filter", row(*tested(filtered))
    plain = tested(counts, fit_type="mean", independent_filtering=False)
    yield "mean trend, no filter", row(*plain)


def load(path):
    table = pd.read_csv(path, dtype={"gene": str, "feature": str})
    genes = table.pop("gene")
    index = pd.Index(genes + ":" + table.pop("feature"), name="bin")
    return table.set_axis(index), genes.set_axis(index)


def main():
    path, size, first, last = Path(sys.argv[1]), *map(int, sys.argv[2:5])
    counts, genes = load(path)
    rows = []
    for number in range(first, last + 1):
        names = split(counts.columns, size, number)
        condition = pd.Series(np.repeat(["a", "b"], size), index=names)
        if len(sys.argv) > 6:
            condition.rename_axis("sample").rename("condition").to_csv(
                Path(sys.argv[6]) / f"{size}-{number:03d}.csv"
            )
        for setting, found in remedies(
            counts[names], genes, condition, path.name.startswith("all")
        ):
            for level in ("calls_05", "calls_10"):
                calls = found.get(level)
                found[level] = None if calls is None else len(calls)
                if setting == "default":
                    found[level.replace("calls", "bins")] = " ".join(calls)
            rows.append({"size": size, "split": number, "setting": setting} | found)
    pd.DataFrame(rows).to_csv(sys.argv[5], index=False)


if __name__ == "__main__":
    main()
