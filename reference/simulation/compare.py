"""Score the pinned R simulations and preserve rejected replicates."""

import argparse
from contextlib import nullcontext
from functools import partial
from pathlib import Path
from unittest.mock import patch

import numpy as np
import pandas as pd
import scalar_model

import exonara

# The settings under which the study was designed.
MATCHING = {"fit_type": "mean", "independent_filtering": False}


def score(truth, bh, prefix):
    calls = np.asarray(bh) < 0.05
    return {
        prefix + "_fdp": (calls & ~truth).sum() / max(1, calls.sum()),
        prefix + "_power": calls[truth].mean() if truth.any() else np.nan,
        prefix + "_calls": calls.sum(),
    }


def compare(seed, ref, test_deu=scalar_model.test_deu):
    ref = ref.set_index("id")
    n = 4 if seed // 100 in (861, 863) else 6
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
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("destination", type=Path)
    parser.add_argument("--holdout", action="store_true", help="Use seeds 86301–12 and 86401–12")
    parser.add_argument("--fisher", action="store_true", help="Try ridge Fisher scoring")
    parser.add_argument("--core", action="store_true", help="Use the current package")
    args = parser.parse_args()
    test = partial(exonara.test_deu, **MATCHING) if args.core else scalar_model.test_deu
    solver = nullcontext()
    if args.fisher:
        from fisher import fisher_raw

        solver = patch("scalar_model._raw_dispersion", fisher_raw)
    shift = 200 if args.holdout else 0
    rows = []
    for base in [*range(86101, 86113), *range(86201, 86213)]:
        seed = base + shift
        ref = pd.read_csv(args.source / f"{seed}.csv")
        try:
            if "error" in ref:
                raise ValueError(ref.error.iloc[0])
            with solver:
                rows.extend(compare(seed, ref, test))
        except (ValueError, RuntimeError, ArithmeticError) as exc:
            rows.append(dict(seed=seed, failed=True, rejection=str(exc)))
    report = pd.DataFrame(rows)
    report.to_csv(args.destination, index=False, mode="x")
    print(report.failed.value_counts())
    raise SystemExit(int(report.failed.any()))
