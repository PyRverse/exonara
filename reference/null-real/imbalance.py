"""Do uneven splits have more false calls? Exploratory, made after the main results were seen.

Usage: python reference/null-real/imbalance.py COUNTS.csv PY_DIR SPLIT_DIR

The usage of a bin is the log of its share of the gene's reads. The first principal component
of the usages gives each sample one number. A split is uneven if its groups differ in it.
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd


def main():
    counts, results, splits = map(Path, sys.argv[1:])
    table = pd.read_csv(counts)
    gene = table.pop("gene")
    table = table.drop(columns="feature")
    usage = np.log((table + 1) / (table.groupby(gene).transform("sum") + 5))
    usage = usage[table.mean(axis=1) > 50]
    usage = usage.sub(usage.mean(axis=1), axis=0)
    _, size, vectors = np.linalg.svd(usage.to_numpy(), full_matrices=False)
    first = pd.Series(vectors[0], index=table.columns)
    print(f"Share of the first component: {size[0] ** 2 / (size**2).sum():.0%}")
    found = pd.concat([pd.read_csv(path) for path in sorted(results.glob("*.csv"))])
    found = found[found.setting == "default"].copy()
    found["uneven"] = [
        first[split.index].groupby(split).mean().diff().abs().iloc[-1]
        for split in (
            pd.read_csv(splits / f"{row.size}-{row.split:03d}.csv", index_col="sample").condition
            for row in found[["size", "split"]].itertuples(index=False)
        )
    ]
    for size, part in found.groupby("size"):
        top = part.uneven >= part.uneven.quantile(0.75)
        rank = part.uneven.corr(part.calls_05, method="spearman")
        print(f"{size} against {size}: rank correlation {rank:.2f}")
        for name, group in (("most uneven quarter", part[top]), ("others", part[~top])):
            calls = group.calls_05
            print(f"  {name}: {(calls > 0).mean():.0%} with a false call, mean {calls.mean():.1f}")
        share = part.p_below_05 / part.tested
        print(f"  p < 0.05: {share.min():.1%} to {share.max():.1%}, median {share.median():.1%}")


if __name__ == "__main__":
    main()
