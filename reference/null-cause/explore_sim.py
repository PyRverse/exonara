"""Exploratory, decided after the first results: does the true dispersion fix the simulation?

Usage: python reference/null-cause/explore_sim.py COUNTS.csv BINS76.csv SIZE FIRST LAST OUT.csv

Same data sets as simulate.py. Each is tested with the defaults and with the dispersion that
generated it. The default p-values are also turned into F-type p-values, as an F test with
1 and the residual degrees of freedom of the bin would give from the same statistic, and
adjusted by Benjamini-Hochberg without a filter.
"""

import sys

import numpy as np
import pandas as pd
from scipy.stats import chi2, f
from simulate import simulate
from study import HIGHEST, LOWEST, fit, load, summary


def false_discovery(p):
    """Benjamini-Hochberg over the finite p-values, without a filter."""
    p = p[np.isfinite(p)]
    order = np.argsort(p)
    scaled = p[order] * len(p) / np.arange(1, len(p) + 1)
    adjusted = np.empty_like(p)
    adjusted[order] = np.minimum.accumulate(scaled[::-1])[::-1].clip(max=1)
    return adjusted


def main():
    path, bins_path, size, first, last, output = sys.argv[1:]
    counts, genes = load(path)
    bins76 = pd.read_csv(bins_path, index_col="bin")
    rows = []
    for number in range(int(first), int(last) + 1):
        for kind in ("trend", "raw of each bin"):
            values, condition = simulate(counts, bins76, int(size), number, kind)
            column = "dispersion_trend" if kind == "trend" else "dispersion_raw"
            true = bins76[column].reindex(counts.index).fillna(1.0).clip(LOWEST, HIGHEST)
            base = {"size": int(size), "split": number}
            default, caught = fit(values, genes, condition)
            rows.append(base | {"setting": f"simulated, {kind}"} | summary(default, caught))
            known, caught = fit(values, genes, condition, dispersions=true)
            rows.append(base | {"setting": f"simulated, {kind}, true dispersion"} | summary(known))
            table = default.table
            df = default.diagnostics["residual_df"]
            p = f.sf(chi2.isf(table.pvalue.to_numpy(), 1), 1, df)
            rows.append(
                base
                | {
                    "setting": f"simulated, {kind}, F-type",
                    "tested": int(np.isfinite(p).sum()),
                    "p_below_05": int((p < 0.05).sum()),
                    "p_below_1e3": int((p < 1e-3).sum()),
                    "p_below_1e4": int((p < 1e-4).sum()),
                    "p_below_1e5": int((p < 1e-5).sum()),
                    "calls_05": int((false_discovery(p) < 0.05).sum()),
                }
            )
        pd.DataFrame(rows).to_csv(output, index=False)


if __name__ == "__main__":
    main()
