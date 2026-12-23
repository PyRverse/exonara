"""Trace the raw dispersion searches of the scalar code beside recorded DESeq2 searches.

The observer repeats scalar_model._dispersion_line_search and records its decisions.
Every traced search is checked for bitwise equality with the runtime function, so the
ordinary run is the runtime result. Runs that substitute R values are diagnostics.

Usage, with PYTHONPATH=tests:
python reference/search/replay.py NEW_OUTPUT_DIR --trace DIR TABLE.csv [TABLE.csv ...]
TRACE holds the output of trace.R for the same tables. Exits 1 if any ordinary run
fails the original budgets.
"""

import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from contextlib import contextmanager
from functools import partial
from pathlib import Path
from unittest.mock import patch

import numpy as np
import pandas as pd
import scalar_model as model
from scalar_model import test_deu

ATOL, RTOL = 1e-6, 1e-4  # the unchanged dispersion budget
# A full step from a converged start changes the objective by score^2 * (1 - curvature / 2).
# The Armijo test then accepts it, and the grid follows, when curvature is below this value.
CRITICAL_CURVATURE = 2 * (1 - 1e-4)
CONVERGED_SCORE = 1e-3


def observe(initial, y, x, mu):
    """Repeat the raw search and return its decisions, or fail if it is not the runtime's."""
    args = (y, x, mu, None, None)
    a = float(np.log(initial))
    lp = -model._cr_objective(a, *args)
    score = model._dispersion_score(a, *args)
    step = 1e-4
    curvature = (
        model._dispersion_score(a - step, *args) - model._dispersion_score(a + step, *args)
    ) / (2 * step)
    record = dict(start=a, first_score=score, curvature=curvature)
    kappa, accepted = 1.0, 0
    for iteration in range(1, 101):
        if a + kappa * score < -30:
            kappa = (-30 - a) / score
        if a + kappa * score > 10:
            kappa = (10 - a) / score
        candidate = a + kappa * score
        gain = -model._cr_objective(candidate, *args) - lp
        required = kappa * 1e-4 * score**2
        # The runtime compares lp_new with lp + required, which rounds differently.
        accept = gain + lp >= lp + required
        if iteration == 1:
            record.update(first_gain=gain, first_required=required, first_accepted=accept)
        if accept:
            accepted += 1
            a = candidate
            if gain < 1e-6 or a < np.log(model.MIN_DISPERSION / 10):
                break
            lp = gain + lp
            score = model._dispersion_score(a, *args)
            kappa = min(kappa * 1.1, 1.0)
            if accepted % 5 == 0:
                kappa /= 2
        else:
            kappa /= 2
    record.update(iterations=iteration, accepted=accepted, end=a)
    return record


@contextmanager
def tracing(searches, estimates):
    """Record raw searches and estimates in bin order, without changing results."""
    search, raw, grid = (
        model._dispersion_line_search,
        model._raw_dispersion,
        model._dispersion_grid,
    )

    def line_search(initial, y, x, mu, *prior):
        result = search(initial, y, x, mu, *prior)
        if not prior:
            record = observe(initial, y, x, mu)
            if (float(np.exp(record["end"])), record["iterations"]) != result:
                raise ValueError("The observer does not reproduce the runtime search")
            searches[-1].append(record)
        return result

    def dispersion_grid(y, x, mu, maximum, *prior):
        value = grid(y, x, mu, maximum, *prior)
        if not prior:
            last = searches[-1][-1]
            # Positive when the grid value has the lower adjusted profile likelihood.
            last["grid_loss"] = model._cr_objective(np.log(value), y, x, mu) - (
                model._cr_objective(last["end"], y, x, mu)
            )
        return value

    def raw_dispersion(*args):
        searches.append([])
        result = raw(*args)
        estimates.append(result)
        return result

    with (
        patch.object(model, "_dispersion_grid", dispersion_grid),
        patch.object(model, "_dispersion_line_search", line_search),
        patch.object(model, "_raw_dispersion", raw_dispersion),
    ):
        yield


def substitute(values, estimates):
    """Reuse the ordinary raw fits, replacing estimates where a value is supplied."""
    supplied = iter(zip(values, estimates, strict=True))

    def raw_dispersion(*args):
        value, (estimate, fit) = next(supplied)
        return (estimate if value is None else value), fit

    return patch.object(model, "_raw_dispersion", raw_dispersion)


def grid_used(iterations, estimate):
    """The shared fallback rule: one or 100 iterations and not at the lower bound."""
    return iterations in (1, 100) and estimate > model.MIN_DISPERSION * 10


def last_raw(searches):
    """The final raw search per bin decides whether the grid is used."""
    return searches[searches.stage == "raw"].groupby("id", sort=False).last()


def compare(table, reference):
    """Apply the original budgets to one run against the recorded R run."""
    outside = ~np.isclose(table.dispersion, reference.final, atol=ATOL, rtol=RTOL)
    raw = ~np.isclose(table.dispersion_raw, reference.raw, atol=ATOL, rtol=RTOL)
    return dict(
        failed_bins=int(outside.sum()),
        raw_outside=int(raw.sum()),
        max_raw_error=float(abs(table.dispersion_raw - reference.raw).max()),
        trend_error=float(abs(table.dispersion_trend - reference.trend).max()),
        max_final_error=float(abs(table.dispersion - reference.final).max()),
        invalid_python=int((table.status != "ok").sum()),
        invalid_r=int(reference.bh.isna().sum()),
        outlier_changes=int((table.dispersion_outlier != reference.outlier).sum()),
        bh_changes=int(((table.padj < 0.05) != (reference.bh < 0.05)).sum()),
        r_calls=int((reference.bh < 0.05).sum()),
        python_calls=int((table.padj < 0.05).sum()),
    )


def run(counts, genes, condition, reference, r_searches):
    """Ordinary run, both diagnostic substitutions and a per-bin decision table."""
    prior = 0.25 if counts.shape[1] < 6 else None
    searches, estimates = [], []
    with tracing(searches, estimates):
        table = test_deu(counts, genes, condition, prior_variance=prior).table
    if len(searches) != len(table) or not table.index.equals(reference.index):
        raise ValueError("Expected one raw estimate per aligned bin")
    ours = pd.DataFrame([s[-1] | dict(rounds=len(s)) for s in searches], index=table.index)
    theirs = last_raw(r_searches).loc[table.index]
    bins = pd.DataFrame(
        dict(
            py_rounds=ours.rounds,
            py_start=ours.start,
            py_first_score=ours.first_score,
            py_curvature=ours.curvature,
            py_first_gain=ours.first_gain,
            py_first_required=ours.first_required,
            py_iterations=ours.iterations,
            py_accepted=ours.accepted,
            py_grid=[
                grid_used(i, np.exp(e)) for i, e in zip(ours.iterations, ours.end, strict=True)
            ],
            py_grid_loss=ours.get("grid_loss", pd.Series(np.nan, index=table.index)),
            r_rounds=r_searches[r_searches.stage == "raw"].groupby("id").size().loc[table.index],
            r_start=theirs.start,
            r_first_score=theirs.first_score,
            r_iterations=theirs.iterations,
            r_accepted=theirs.accepted,
            r_last_change=theirs.last_change,
            r_grid=[
                grid_used(i, np.exp(e)) for i, e in zip(theirs.iterations, theirs.end, strict=True)
            ],
            py_raw=table.dispersion_raw,
            r_raw=reference.raw,
            py_trend=table.dispersion_trend,
            r_trend=reference.trend,
            py_final=table.dispersion,
            r_final=reference.final,
        ),
        index=table.index,
    )
    report = dict(ordinary=compare(table, reference))
    branch = bins.py_grid != bins.r_grid
    for name, mask in (
        ("diagnostic_r_raw_all", np.ones(len(bins), dtype=bool)),
        ("diagnostic_r_raw_where_grid_differs", branch.to_numpy()),
    ):
        values = [r if use else None for r, use in zip(reference.raw, mask, strict=True)]
        with substitute(values, estimates):
            fit = test_deu(counts, genes, condition, prior_variance=prior).table
        report[name] = compare(fit, reference)
    return bins, report


def summarize(bins, report):
    """Count grid decisions, and how well the curvature rule predicts them."""
    floor = bins.r_start < np.log(model.MIN_DISPERSION * 10)
    near = bins[~floor & (bins.py_first_score.abs() < CONVERGED_SCORE)]
    rule = near.py_curvature < CRITICAL_CURVATURE
    margin = near.py_first_score**2 * (1 - 1e-4 - near.py_curvature / 2).abs()
    grid = near[near.py_grid]
    raw = ~np.isclose(bins.py_raw, bins.r_raw, atol=ATOL, rtol=RTOL)
    differs = bins.py_grid != bins.r_grid
    return report | dict(
        bins=len(bins),
        floor_bins=int(floor.sum()),
        python_grid=int(bins.py_grid.sum()),
        r_grid=int(bins.r_grid.sum()),
        grid_differs=list(bins.index[differs]),
        raw_outside_without_grid_difference=list(bins.index[raw & ~differs]),
        converged=dict(
            bins=len(near),
            r_grid=int(near.r_grid.sum()),
            python_differs_from_r=int((near.py_grid != near.r_grid).sum()),
            rule_differs_from_r=int((rule != near.r_grid).sum()),
            rule_differs_from_python=int((rule != near.py_grid).sum()),
            largest_margin_where_rule_differs_from_r=float(margin[rule != near.r_grid].max())
            if (rule != near.r_grid).any()
            else None,
            grid_loss_positive=int((grid.py_grid_loss > 0).sum()),
            grid_values=len(grid),
            sum_log_shift=float((np.log(grid.py_raw) - grid.py_start).abs().sum()),
            max_log_shift=float((np.log(grid.py_raw) - grid.py_start).abs().max())
            if len(grid)
            else None,
        ),
    )


def load(path, trace):
    """Read one count table and its recorded R run, requiring identical bin order."""
    frame = pd.read_csv(path)
    if "feature_id" in frame:
        frame = frame.set_index("feature_id")
        genes = frame.pop("gene_id")
        counts = frame
    else:
        frame.index = frame.gene + ":" + frame.id
        genes = frame.gene
        counts = frame[[c for c in frame if c[0] == "s" and c[1:].isdigit()]]
    n = counts.shape[1]
    condition = pd.Series(
        [0, 0, 0, 1, 1] if n == 5 else np.repeat([0, 1], n // 2), index=counts.columns
    )
    reference = pd.read_csv(trace / f"{path.stem}-bins.csv", index_col="id")
    searches = pd.read_csv(trace / f"{path.stem}-searches.csv")
    if not reference.index.equals(counts.index.rename("id")):
        raise ValueError(f"Bin IDs differ from the R trace: {path.name}")
    return counts, genes, condition, reference, searches


def process(path, trace):
    bins, report = run(*load(path, trace))
    bins.insert(0, "dataset", path.stem)
    return path.stem, bins, summarize(bins, report)


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("output", type=Path)
    parser.add_argument("--trace", type=Path, required=True)
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("tables", type=Path, nargs="+")
    args = parser.parse_args()
    args.output.mkdir(parents=True)
    with ProcessPoolExecutor(args.jobs) as pool:
        results = list(pool.map(partial(process, trace=args.trace), args.tables))
    pd.concat([bins for _, bins, _ in results]).to_csv(
        args.output / "bins.csv", index_label="id", float_format="%.17g"
    )
    summary = {name: report for name, _, report in results}
    (args.output / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    failed = 0
    for name, report in summary.items():
        ordinary = report["ordinary"]
        bad = any(
            ordinary[k]
            for k in (
                "failed_bins",
                "invalid_python",
                "invalid_r",
                "outlier_changes",
                "bh_changes",
            )
        )
        failed += bad
        print(
            name,
            "FAIL" if bad else "PASS",
            ordinary["failed_bins"],
            "with R raw where the grid differs:",
            report["diagnostic_r_raw_where_grid_differs"]["failed_bins"],
        )
    print(f"{failed} of {len(summary)} runs failed")
    return int(failed > 0)


if __name__ == "__main__":
    raise SystemExit(main())
