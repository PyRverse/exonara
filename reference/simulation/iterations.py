"""Record the last raw dispersion search for the four divergent bins under Fisher scoring.

Usage: python reference/simulation/iterations.py GENERATED_DIR search.csv OUTPUT.csv

The first-step gains are at round-off scale. They depend on the floating-point
platform and BLAS, so treat them as diagnostics rather than reference values.
"""

import argparse
import csv
from pathlib import Path
from unittest.mock import patch

import numpy as np
import pandas as pd
import scalar_model as model
from fisher import fisher_raw
from scalar_model import test_deu


def first_gain(initial, y, x, mu):
    """Objective gain of the first full proposal, with the search's bounds."""
    a = float(np.log(initial))
    score = model._dispersion_score(a, y, x, mu, None, None)
    candidate = float(np.clip(a + score, -30, 10))
    return model._cr_objective(a, y, x, mu, None, None) - model._cr_objective(
        candidate, y, x, mu, None, None
    )


def trace(seed, frame, bins):
    n = 4 if seed // 100 in (861, 863) else 6
    frame = frame.set_index("id")
    counts = frame.loc[:, "s1" : f"s{n}"]
    condition = pd.Series(np.repeat([0, 1], n // 2), index=counts.columns)
    search = model._dispersion_line_search
    calls, searches = [], []

    def record(initial, y, x, mu, *rest):
        result = search(initial, y, x, mu, *rest)
        if not rest:
            calls.append((result[1], first_gain(initial, y, x, mu)))
        return result

    def raw(y, x, offset):
        calls.clear()
        result = fisher_raw(y, x, offset)
        searches.append(calls[-1])
        return result

    with (
        patch.object(model, "_dispersion_line_search", record),
        patch.object(model, "_raw_dispersion", raw),
    ):
        table = test_deu(
            counts, frame.gene, condition, prior_variance=0.25 if n == 4 else None
        ).table
    if len(searches) != len(table):
        raise ValueError("Expected one raw search per bin")
    position = {name: i for i, name in enumerate(table.index)}
    return {name: searches[position[name]] for name in bins}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("search", type=Path)
    parser.add_argument("destination", type=Path)
    args = parser.parse_args()
    with args.search.open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    targets = {}
    for row in rows:
        targets.setdefault(int(row["seed"]), []).append(row["id"].split(":")[1])
    traced = {}
    for seed, bins in targets.items():
        frame = pd.read_csv(args.source / f"{seed}.csv")
        for name, value in trace(seed, frame, bins).items():
            traced[seed, name] = value
    report = pd.DataFrame(
        [
            dict(
                seed=row["seed"],
                id=row["id"],
                python_iterations=traced[int(row["seed"]), row["id"].split(":")[1]][0],
                r_iterations=int(row["iterations"]),
                python_first_gain=traced[int(row["seed"]), row["id"].split(":")[1]][1],
            )
            for row in rows
        ]
    )
    report.to_csv(args.destination, index=False, mode="x", float_format="%.17g")
    print(report.to_string(index=False))


if __name__ == "__main__":
    main()
