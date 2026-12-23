"""How many calls each remedy leaves in data with real changes.

Usage: python reference/null-real/cost.py DATA_DIR OUTPUT.csv NAME [NAME ...]

DATA_DIR holds the tables that reference/core/pasilla.py and reference/real/tables.py write.
"""

import sys
from pathlib import Path

import pandas as pd
from run import load, remedies


def main():
    folder, output, *names = sys.argv[1:]
    rows = []
    for name in names:
        counts, genes = load(Path(folder) / f"{name}-counts.csv")
        samples = pd.read_csv(Path(folder) / f"{name}-samples.csv", index_col="sample")
        for setting, found in remedies(counts, genes, samples["condition"]):
            calls = len(found["calls_05"])
            rows.append((name, setting, calls, found["genes_05"]))
    table = pd.DataFrame(rows, columns=["data", "setting", "calls_05", "genes_05"])
    table.to_csv(output, index=False)
    print(table.to_string(index=False))


if __name__ == "__main__":
    main()
