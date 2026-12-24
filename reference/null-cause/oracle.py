"""Values of the skin data that a single study could not know, from all 76 samples.

Usage: python reference/null-cause/oracle.py COUNTS.csv ALL-COUNTS.csv OUTPUT_DIR

Writes bins76.csv (mean, raw and trend dispersion of every bin of COUNTS.csv, fitted on all
samples with two alternating dummy groups) and factors76.csv (the first five principal
components of exon usage over ALL-COUNTS.csv).
"""

import sys
from pathlib import Path

import pandas as pd
from study import factors, fit, load, usage


def main():
    counts_path, all_path, out = sys.argv[1:]
    out = Path(out)
    counts, genes = load(counts_path)
    names = sorted(counts.columns)
    dummy = pd.Series(["a", "b"] * (len(names) // 2) + ["a"] * (len(names) % 2), index=names)
    result, caught = fit(counts, genes, dummy)
    table = result.table[["exon_base_mean", "dispersion_raw", "dispersion_trend", "dispersion"]]
    table.to_csv(out / "bins76.csv")
    print(result.diagnostics["dispersion_fit"], result.diagnostics.get("dispersion_trend"), caught)
    every, every_genes = load(all_path)
    found = factors(usage(every, every_genes), 5)
    found.rename_axis("sample").to_csv(out / "factors76.csv")


if __name__ == "__main__":
    main()
