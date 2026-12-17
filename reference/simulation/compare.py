"""Score the pinned R simulations and preserve rejected replicates."""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

from exonara import test_deu


def score(truth, bh, prefix):
    calls = np.asarray(bh) < 0.05
    return {
        prefix + "_fdp": (calls & ~truth).sum() / max(1, calls.sum()),
        prefix + "_power": calls[truth].mean() if truth.any() else np.nan,
        prefix + "_calls": calls.sum(),
    }


def compare(seed, ref):
    ref = ref.set_index("id")
    n = 4 if seed < 86200 else 6
    counts = ref.loc[:, "s1" : f"s{n}"]
    condition = pd.Series(np.repeat([0, 1], n // 2), index=counts.columns)
    fit = test_deu(counts, ref.gene, condition, prior_variance=0.25 if n == 4 else None)
    tab = fit.table
    if not tab.index.equals(ref.index):
        raise ValueError("Changed bin order")
    truth = np.arange(len(tab)) < 12
    diff = ~np.isclose(tab.dispersion, ref.final, atol=1e-6, rtol=1e-4)
    calls = (tab.padj < 0.05) != (ref.bh < 0.05)
    flags = tab.dispersion_outlier != ref.outlier
    missing = tab.padj.isna() | ref.bh.isna()
    return [
        dict(
            seed=seed,
            samples=n,
            failed=bool((diff | calls | flags | missing).any()),
            py_invalid=tab.padj.isna().sum(),
            r_invalid=ref.bh.isna().sum(),
            statuses=str(tab.status.value_counts().to_dict()),
            size_error=max(abs(fit.size_factors.to_numpy() - ref.size_factor.to_numpy()[:n])),
            raw_error=abs(tab.dispersion_raw - ref.raw).max(),
            trend_error=abs(tab.dispersion_trend - ref.trend).max(),
            final_error=abs(tab.dispersion - ref.final).max(),
            outside=diff.sum(),
            outlier_changes=flags.sum(),
            discordant=calls.sum(),
            **score(truth, tab.padj, "py"),
            **score(truth, ref.bh, "r"),
        )
    ]


if __name__ == "__main__":
    source, destination = map(Path, sys.argv[1:])
    rows = []
    for seed in [*range(86101, 86113), *range(86201, 86213)]:
        ref = pd.read_csv(source / f"{seed}.csv")
        try:
            if "error" in ref:
                raise ValueError(ref.error.iloc[0])
            rows.extend(compare(seed, ref))
        except (ValueError, RuntimeError, ArithmeticError) as exc:
            rows.append(dict(seed=seed, failed=True, rejection=str(exc)))
    report = pd.DataFrame(rows)
    report.to_csv(destination, index=False, mode="x")
    print(report.failed.value_counts())
    raise SystemExit(int(report.failed.any()))
