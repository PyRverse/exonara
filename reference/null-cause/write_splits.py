"""Sample tables of the splits, for reference/null-real/fit.R.

Usage: python reference/null-cause/write_splits.py COUNTS.csv SIZE FIRST LAST SPLITS_DIR
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from study import load, split


def main():
    path, size, first, last, folder = sys.argv[1:]
    counts, _ = load(path)
    size = int(size)
    for number in range(int(first), int(last) + 1):
        names = split(counts.columns, size, number)
        condition = pd.Series(np.repeat(["a", "b"], size), index=names, name="condition")
        condition.rename_axis("sample").to_csv(Path(folder) / f"{size}-{number:03d}.csv")


if __name__ == "__main__":
    main()
