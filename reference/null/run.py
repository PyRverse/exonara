"""Test the data sets without changes and count false calls, as docs/null-protocol.md says.

Usage: python reference/null/run.py SIZE FIRST LAST OUTPUT.csv

One row per data set and setting. The called bins are kept for the comparison with R.
"""

import sys
import warnings

import pandas as pd
from simulate import simulate

from exonara import test_deu

SETTINGS = {
    "default": {},
    "mean trend, no filter": {"fit_type": "mean", "independent_filtering": False},
}


def run(size, number):
    data = simulate(size, number)
    for setting, options in SETTINGS.items():
        row = {"size": size, "set": number, "setting": setting, "error": ""}
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            try:
                result = test_deu(*data, **options)
            except (ValueError, FloatingPointError) as error:
                yield row | {"error": str(error)}
                continue
        table = result.table
        row |= {
            "trend": result.diagnostics["dispersion_fit"],
            "warnings": len(caught),
            "tested": int(table.pvalue.notna().sum()),
            "p_below_05": int((table.pvalue < 0.05).sum()),
            "calls_05": " ".join(table.index[table.padj < 0.05]),
            "calls_10": " ".join(table.index[table.padj < 0.1]),
            "genes_05": int((result.gene_qvalues < 0.05).sum()),
            "genes_10": int((result.gene_qvalues < 0.1).sum()),
        }
        yield row


if __name__ == "__main__":
    size, first, last = map(int, sys.argv[1:4])
    rows = [row for number in range(first, last + 1) for row in run(size, number)]
    pd.DataFrame(rows).to_csv(sys.argv[4], index=False)
