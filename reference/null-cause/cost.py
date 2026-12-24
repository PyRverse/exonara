"""Calls left in data with real changes when estimated factors are covariates (Q2).

Usage: python reference/null-cause/cost.py DATA_DIR OUTPUT.csv NAME [NAME ...]

DATA_DIR holds the tables of reference/null-real/cost.py (NAME-counts.csv, NAME-samples.csv).
"""

import sys
from pathlib import Path

import pandas as pd
from study import factors, fit, load, summary, usage


def main():
    folder, output, *names = sys.argv[1:]
    rows = []
    for name in names:
        counts, genes = load(Path(folder) / f"{name}-counts.csv")
        condition = pd.read_csv(Path(folder) / f"{name}-samples.csv", index_col="sample")
        condition = condition.condition
        default, _ = fit(counts, genes, condition)
        calls = set(default.table.index[default.table.padj < 0.05])
        settings = {"default": {}}
        for k in (1, 2):
            found = factors(usage(counts[condition.index], genes), k, condition)
            settings[f"estimated factors, k={k}"] = {"covariates": found}
        for setting, options in settings.items():
            result, caught = fit(counts, genes, condition, **options)
            row = summary(result, caught, keep_bins=False)
            kept = set(result.table.index[result.table.padj < 0.05])
            rows.append({"data": name, "setting": setting} | row | {"shared": len(kept & calls)})
    table = pd.DataFrame(rows)
    table.to_csv(output, index=False)
    print(table[["data", "setting", "calls_05", "shared", "genes_05", "p_below_1e4"]])


if __name__ == "__main__":
    main()
