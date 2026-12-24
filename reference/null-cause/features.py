"""Where the false calls of the skin data fall (Q1 bin width, Q3 dispersion, Q4).

Usage: python reference/null-cause/features.py EXTRA_DIR OUTPUT.csv SKIN_RESULT.csv [...]

EXTRA_DIR is the folder given to splits.py: bins.csv, bins76.csv and pvalues/skin-*.csv.gz.
For each size, compares the share of a kind of bin among the calls at padj < 0.05 with
its share among the tested bins, pooled over splits.
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd


def main():
    extra, output, *paths = sys.argv[1:]
    extra = Path(extra)
    bins = pd.read_csv(extra / "bins.csv", index_col="bin")
    bins76 = pd.read_csv(extra / "bins76.csv", index_col="bin")
    high = bins76.dispersion_raw > 4 * bins76.dispersion_trend
    rows = []
    for size in (3, 5):
        tested, called = [], []
        for path in sorted((extra / "pvalues").glob(f"skin-{size}-*.csv.gz")):
            table = pd.read_csv(path, index_col=0)
            table = table[table.pvalue.notna()].copy()
            table["split"] = int(path.name.split("-")[2].split(".")[0])
            decile = pd.qcut(table.exon_base_mean.rank(method="first"), 10, labels=False)
            table["decile"] = decile + 1
            tested.append(table)
            called.append(table[table.padj < 0.05])
        tested, called = pd.concat(tested), pd.concat(called)
        kinds = {
            "shorter than the read (79 bases)": lambda t: bins.width.reindex(t.index) < 79,
            "on chromosome X or Y": lambda t: bins.chromosome.reindex(t.index).isin(
                ["chrX", "chrY"]
            ),
            "76-sample raw dispersion above 4 times the trend": lambda t: high.reindex(
                t.index
            ).fillna(False),
            "split raw dispersion above 4 times the split trend": lambda t: (
                t.dispersion_raw > 4 * t.dispersion_trend
            ),
            "lowest tenth of mean count in the split": lambda t: t.decile == 1,
            "highest tenth of mean count in the split": lambda t: t.decile == 10,
        }
        for name, rule in kinds.items():
            rows.append(
                {
                    "size": size,
                    "measure": f"share {name}",
                    "among tested": f"{rule(tested).mean():.1%}",
                    "among calls": f"{rule(called).mean():.1%}",
                }
            )
        genes = pd.Series(called.index.str.rsplit(":", n=1).str[0]).value_counts()
        half = int(np.searchsorted(genes.cumsum().to_numpy(), genes.sum() / 2) + 1)
        repeats = called.index.value_counts()
        splits_with = called.groupby("split").size().sort_values(ascending=False)
        top = int(np.searchsorted(splits_with.cumsum().to_numpy(), splits_with.sum() / 2) + 1)
        found = {
            "calls, all splits": len(called),
            "distinct genes called": len(genes),
            "genes holding half of the calls": half,
            "distinct bins called": len(repeats),
            "bins called in 5 or more splits": int((repeats >= 5).sum()),
            "splits holding half of the calls": top,
            "most called genes": " ".join(f"{g} ({n})" for g, n in genes.head(5).items()),
        }
        for name, value in found.items():
            rows.append({"size": size, "measure": name, "among calls": value})
    frames = [pd.read_csv(path) for path in paths]
    results = pd.concat(frames)
    if "one_sample_calls" in results:
        part = results[results.one_sample_calls.notna()]
        for size, group in part.groupby("size"):
            rows.append(
                {
                    "size": size,
                    "measure": "calls driven by one sample (first 20 splits)",
                    "among calls": f"{int(group.one_sample_driven.sum())} of "
                    f"{int(group.one_sample_calls.sum())}",
                }
            )
    table = pd.DataFrame(rows)
    table.to_csv(output, index=False)
    print(table.to_string(index=False))


if __name__ == "__main__":
    main()
