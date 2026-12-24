"""Negative binomial counts with the shape of the skin data, without any change (Q0).

Usage: python reference/null-cause/simulate.py COUNTS.csv BINS76.csv SIZE FIRST LAST OUTPUT.csv

Every bin keeps its mean over all 76 samples (exon_base_mean of bins76.csv). The samples are
independent and get the size factors of the null-real split with the same number. Three kinds
of dispersion: the 76-sample trend, the trend times log-normal noise (sd 0.5), and the raw
76-sample dispersion of each bin.
"""

import sys

import numpy as np
import pandas as pd
from study import HIGHEST, LOWEST, fit, load, split, summary

from exonara import estimate_size_factors


def simulate(counts, bins76, size, number, kind):
    names = split(counts.columns, size, number)
    depth = estimate_size_factors(counts[names]).to_numpy()
    rng = np.random.default_rng(70000 + 1000 * size + number)
    mean = bins76.exon_base_mean.reindex(counts.index).fillna(0).to_numpy()
    trend = bins76.dispersion_trend.reindex(counts.index)
    if kind == "trend":
        dispersion = trend.to_numpy()
    elif kind == "trend with noise":
        dispersion = trend.to_numpy() * np.exp(rng.normal(0, 0.5, len(trend)))
    else:
        dispersion = bins76.dispersion_raw.reindex(counts.index).to_numpy()
    dispersion = np.clip(np.nan_to_num(dispersion, nan=1.0), LOWEST, HIGHEST)
    expected = mean[:, None] * depth[None, :]
    shape = 1 / dispersion[:, None]
    values = rng.negative_binomial(shape, shape / (shape + expected))
    samples = [f"s{i:02d}" for i in range(2 * size)]
    condition = pd.Series(np.repeat(["a", "b"], size), index=samples)
    return pd.DataFrame(values, index=counts.index, columns=samples), condition


def main():
    path, bins_path, size, first, last, output = sys.argv[1:]
    counts, genes = load(path)
    bins76 = pd.read_csv(bins_path, index_col="bin")
    rows = []
    for number in range(int(first), int(last) + 1):
        for kind in ("trend", "trend with noise", "raw of each bin"):
            values, condition = simulate(counts, bins76, int(size), number, kind)
            result, caught = fit(values, genes, condition)
            row = {"size": int(size), "split": number, "setting": f"simulated, {kind}"}
            rows.append(row | summary(result, caught))
        pd.DataFrame(rows).to_csv(output, index=False)


if __name__ == "__main__":
    main()
