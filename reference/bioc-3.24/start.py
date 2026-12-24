"""Try the second optimizer with the start value of DESeq2 1.54.2. Exploratory.

Usage: python reference/bioc-3.24/start.py [R_RESULT.csv]

The default is fallback.csv, the result of reference/core/fallback.R with DESeq2 1.54.2. If
the usual fit has no usable coefficients, DESeq2 1.52.0 and Exonara pass natural-log start
values as if they were log2 values. DESeq2 1.54.2 converts them. This script does the same
without changing Exonara, and prints the comparison with R for both starts.
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import chi2

from exonara import _fit

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "core"))
from compare import fallback_data

HERE = Path(__file__).resolve().parent
released = _fit.optimize_bin
statistics = []


def converted(y, matrix, factors, alpha, start):
    """Give the optimizer log2 values if ``start`` holds the natural-log start values."""
    natural = np.linalg.lstsq(matrix, np.log(y / factors + 0.1), rcond=None)[0]
    if np.allclose(start, natural, rtol=1e-8, atol=1e-8):
        start = start / np.log(2)
    return released(y, matrix, factors, alpha, start)


def main(path=HERE / "fallback.csv"):
    r = pd.read_csv(path).dropna(subset="stat")
    likelihood_ratio = _fit.likelihood_ratio

    def recorded(*args):
        result = likelihood_ratio(*args)
        statistics.append((result.statistic, result.optimized))
        return result

    _fit.likelihood_ratio = recorded
    for name, optimizer in (("start as in 1.52.0", released), ("start as in 1.54.2", converted)):
        _fit.optimize_bin = optimizer
        print(name)
        for chosen, check in fallback_data(path).items():
            print(
                f"  {chosen}: {check['outside']} of {check['bins']} outside, "
                f"largest {check['largest']:.3g}"
            )
        statistic, optimized = statistics[-1]
        ours = chi2.sf(np.maximum(statistic, 0), 1) < 0.05
        differ = (ours != (r.pvalue < 0.05).to_numpy()) & optimized
        print(f"  p-values on the other side of 0.05: {differ.sum()}")


if __name__ == "__main__":
    main(*sys.argv[1:])
