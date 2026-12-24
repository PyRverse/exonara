"""Exploratory, decided after the first results: two stronger dispersion rules.

Usage: python reference/null-cause/explore_shrink.py KIND COUNTS.csv BINS76.csv SIZE FIRST LAST OUT
       python reference/null-cause/explore_shrink.py cost DATA_DIR OUT NAME [NAME ...]

OUT is a CSV file.

KIND is ``skin`` (the splits of S) or ``sim`` (simulate.py, raw dispersion of each bin).
Rules, each next to the defaults on the same data:

- "trend as floor": the larger of the shrunken dispersion and the trend of the same fit;
- "prior variance 0.25": shrinkage with a fixed prior variance of the log dispersion of
  0.25 instead of the one estimated from the data.
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from simulate import simulate
from study import fit, load, split, summary, supplied


def rules(counts, genes, condition):
    default, caught = fit(counts, genes, condition)
    yield "default", default, caught
    table = default.table
    floor = np.maximum(
        supplied(table.dispersion, counts.index), supplied(table.dispersion_trend, counts.index)
    )
    yield "trend as floor", *fit(counts, genes, condition, dispersions=floor)
    yield "prior variance 0.25", *fit(counts, genes, condition, prior_variance=0.25)


def main():
    if sys.argv[1] == "cost":
        folder, output, *names = sys.argv[2:]
        rows = []
        for name in names:
            counts, genes = load(Path(folder) / f"{name}-counts.csv")
            samples = pd.read_csv(Path(folder) / f"{name}-samples.csv", index_col="sample")
            first = None
            for setting, result, caught in rules(counts, genes, samples.condition):
                calls = set(result.table.index[result.table.padj < 0.05])
                first = calls if first is None else first
                row = summary(result, caught, keep_bins=False) | {"shared": len(calls & first)}
                rows.append({"data": name, "setting": setting} | row)
        pd.DataFrame(rows).to_csv(output, index=False)
        print(pd.DataFrame(rows)[["data", "setting", "calls_05", "shared", "genes_05"]])
        return
    kind, path, bins_path, size, first, last, output = sys.argv[1:]
    counts, genes = load(path)
    bins76 = pd.read_csv(bins_path, index_col="bin")
    rows = []
    for number in range(int(first), int(last) + 1):
        if kind == "sim":
            values, condition = simulate(counts, bins76, int(size), number, "raw of each bin")
        else:
            names = split(counts.columns, int(size), number)
            values = counts[names]
            condition = pd.Series(np.repeat(["a", "b"], int(size)), index=names)
        for setting, result, caught in rules(values, genes, condition):
            label = f"{'simulated, raw of each bin, ' if kind == 'sim' else ''}{setting}"
            row = {"size": int(size), "split": number, "setting": label}
            rows.append(row | summary(result, caught))
        pd.DataFrame(rows).to_csv(output, index=False)


if __name__ == "__main__":
    main()
