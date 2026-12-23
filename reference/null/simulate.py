"""Simulated exon counts without any change in exon usage, as docs/null-protocol.md says.

Usage: python reference/null/simulate.py NEW_DIRECTORY [SETS]

Writes the first SETS data sets (default 50) of each size as CSV files for fit.R.
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

SIZES = (2, 3, 5)
GENES, BINS = 100, 6


def simulate(size, number):
    """Counts, gene of each bin and group of each sample for one data set."""
    rng = np.random.default_rng(1000 * size + number)
    level = rng.normal(np.log(90), 1.2, GENES)
    usage = rng.normal(0, 1, (GENES, BINS))
    mean = np.exp(level[:, None] + usage).ravel()
    depth = rng.uniform(0.7, 1.4, 2 * size)
    second = np.repeat([0, 1], size)
    gene = np.repeat(np.arange(GENES), BINS)
    change = np.where(gene % 2 == 0, 1.8, 1.0)
    expected = mean[:, None] * depth * change[:, None] ** second
    dispersion = (0.04 + 0.5 / expected.mean(axis=1)) * np.exp(rng.normal(0, 0.5, len(mean)))
    shape = 1 / dispersion[:, None]
    values = rng.negative_binomial(shape, shape / (shape + expected))
    index = pd.Index([f"g{g:03d}:E{i % BINS + 1:03d}" for i, g in enumerate(gene)], name="bin")
    samples = [f"s{i:02d}" for i in range(2 * size)]
    counts = pd.DataFrame(values, index=index, columns=samples)
    genes = pd.Series([f"g{g:03d}" for g in gene], index=index)
    condition = pd.Series(np.where(second, "treated", "control"), index=samples)
    return counts, genes, condition


def main():
    folder = Path(sys.argv[1])
    folder.mkdir(parents=True)
    for size in SIZES:
        for number in range(1, int(sys.argv[2]) + 1 if len(sys.argv) > 2 else 51):
            simulate(size, number)[0].to_csv(folder / f"{size}-{number:03d}.csv")


if __name__ == "__main__":
    main()
