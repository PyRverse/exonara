"""Compare exon fold changes with DEXSeq, as docs/output-protocol.md says.

Usage: python reference/fold_changes/compare.py R_DIR NEW_OUTPUT_DIR DATA_DIR [DATA_DIR ...]

R_DIR holds the results of fit.R. The counts of each data set are taken from the first
DATA_DIR that has them. Writes report.json and report.md and exits 1 if a limit fails.
"""

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

from exonara import estimate_fold_changes, test_deu
from exonara.fold_changes import group_usage

# Runs that are also repeated from counts alone.
FROM_COUNTS = {
    f"{name}-condition"
    for name in (
        "two-group",
        "blocked",
        "pasilla",
        "hnrnpc",
        "hnrnpc-runs",
        "hnrnpc-featurecounts",
        "parathyroid-DPN",
        "parathyroid-OHT",
    )
}


def load(folders, reference, label):
    """Counts, sample table, R's table and R's settings of one run."""
    text = {"gene": str, "feature": str}
    meta = json.loads((reference / f"{label}.json").read_text())
    folder = next(f for f in folders if (f / f"{meta['name']}-counts.csv").exists())
    counts = pd.read_csv(folder / f"{meta['name']}-counts.csv", dtype=text)
    genes = counts.pop("gene")
    index = genes + ":" + counts.pop("feature")
    samples = pd.read_csv(folder / f"{meta['name']}-samples.csv", index_col="sample")
    table = pd.read_csv(reference / f"{label}.csv", dtype=text)
    if not index.equals(table.gene + ":" + table.feature):
        raise ValueError("Bins differ between the counts and the R results")
    return counts.set_axis(index), genes.set_axis(index), samples, table.set_axis(index), meta


def from_r_dispersions(counts, genes, samples, table, meta):
    """Fold changes from R's final dispersions and trend."""
    dispersions = table.dispersion.fillna(1).clip(1e-8)
    covariates = samples.drop(columns="condition")
    result = test_deu(
        counts,
        genes,
        samples.condition,
        covariates=covariates if covariates.shape[1] else None,
        dispersions=dispersions,
    )
    if meta["fit_type"] == "parametric":
        a, b = meta["trend"]["asymptDisp"], meta["trend"]["extraPois"]
        result.diagnostics["dispersion_trend"] = {"asymptotic": a, "extra_poisson": b}
    return estimate_fold_changes(
        result, samples[meta["by"]], reference=meta["reference"] or None, max_rows=meta["rows"]
    )


def empty_bins(counts, genes, groups):
    """Tested bins, bins without reads in each group, and genes that have such a bin."""
    others = counts.groupby(genes).transform("sum") - counts
    tested = (counts.sum(axis=1) > 0) & (others.sum(axis=1) > 0)
    empty = counts.T.groupby(groups.reindex(counts.columns)).sum().T == 0
    affected = (tested & empty.any(axis=1)).groupby(genes).transform("any")
    return tested, empty, affected


def judge(difference, limit):
    if isinstance(limit, pd.Series):
        limit = limit.reindex(difference.index)
    outside = difference > limit
    return {
        "bins": int(difference.notna().sum()),
        "outside": int(outside.sum()),
        "largest": float(difference.max()) if difference.notna().any() else None,
        "passed": bool(not outside.any()) if difference.notna().any() else None,
    }


def missing_bins(ours, shipped, tested, empty, silent):
    """Bins missing in only one of the tools, over all bins, and what is special about them."""
    differs = ours.isna() != shipped.isna()
    genes = pd.Series(ours.index.str.rpartition(":").get_level_values(0), index=ours.index)
    filled = (tested & ~empty.any(axis=1)).groupby(genes).transform("sum")
    reasons = {
        "in genes without any read in that group": silent,
        "in genes with no bin with reads in every group": ~silent & (filled == 0),
        "only bin of the gene with reads in every group": ~silent & (filled == 1),
        "for another reason": ~silent & (filled > 1),
    }
    found = {name: int((differs & reason).sum()) for name, reason in reasons.items()}
    return {
        "outside": int(differs.sum()),
        **{name: number for name, number in found.items() if number},
        "passed": bool(not differs.any()),
    }


def deliberate_differences(ours, shipped, limit, single, beside):
    """How far the bins of genes with an empty bin are from DEXSeq as released."""
    judged, alone = beside & limit.notna(), beside & limit.isna()
    notes = {}
    if single.any():
        size = shipped[single].abs()
        notes["R's size for bins without reads in one group, if their gene has some"] = (
            f"{size.min():.3g} to {size.max():.3g}, {(size < 7).sum()} of {len(size)} below 7"
        )
    if judged.any():
        distance = (ours - shipped).abs()[judged]
        other = np.sign(ours[judged]) != np.sign(shipped[judged])
        notes["bins beside empty bins, against R as released"] = (
            f"{len(distance)} bins, largest {distance.max():.3g}, "
            f"{(distance > 0.1).sum()} beyond 0.1, {other.sum()} with another sign"
        )
    if alone.any():
        size = shipped[alone].abs()
        notes["only bin of its gene with reads in every group"] = (
            f"{len(size)} bins, {ours[alone].isna().sum()} missing here; R as released gives up "
            f"to {size.max():.3g}, {(size > 0.1).sum()} beyond 0.1"
        )
    return notes


def same_inputs(counts, genes, samples, table, meta):
    groups = samples[meta["by"]]
    ours = from_r_dispersions(counts, genes, samples, table, meta)
    tested, empty, affected = empty_bins(counts, genes, groups)
    totals = counts.groupby(genes).transform("sum").T.groupby(groups).sum().T
    checks, notes = {}, {}
    failed = []
    for name in ours.columns:
        shipped, converged, limit = (table[f"{p}{name}"] for p in ("", "converged_", "limit_"))
        size = 1e-6 if name.startswith("log2fold_") else 1e-6 + 1e-6 * converged.abs()
        usual, beside = tested & ~affected, tested & affected & ~empty.any(axis=1)
        moved = (ours[name] - converged).abs()
        checks[f"{name}, converged"] = judge(moved[usual], size)
        size = 1e-6 if name.startswith("log2fold_") else 1e-6 + 1e-6 * limit.abs()
        checks[f"{name}, limit"] = judge((ours[name] - limit).abs()[beside], size)
        notes[f"{name}, beside empty bins without a value in R"] = int(limit[beside].isna().sum())
        failed += list(table.index[usual & shipped.isna()])
        if not name.startswith("log2fold_"):
            silent = totals[name.removeprefix("usage_")] == 0
            checks[f"{name}, missing"] = missing_bins(ours[name], shipped, tested, empty, silent)
            continue
        distance = (ours[name] - shipped).abs()[usual]
        own = (shipped - converged).abs()[usual]
        checks[f"{name}, shipped"] = judge(distance, 1e-6 + own)
        far = int((distance > 1e-3).sum())
        checks[f"{name}, shipped in general"] = {
            "beyond 0.001": far,
            "largest": float(distance.max()),
            "passed": bool(far <= 0.01 * len(distance) and distance.max() <= 0.05),
        }
        tail = name.removeprefix("log2fold_")
        one, two = next((a, b) for a in empty.columns for b in empty.columns if tail == f"{a}_{b}")
        single = tested & (empty[one] != empty[two])
        silent = (totals[one] == 0) | (totals[two] == 0)
        checks[f"{name}, missing"] = missing_bins(ours[name], shipped, tested, empty, silent)
        for text, value in deliberate_differences(
            ours[name], shipped, limit, single & ~silent, beside
        ).items():
            notes[f"{name}, {text}"] = value
        good = np.isinf(ours[name][single]) & (np.sign(ours[name]) == np.sign(shipped))[single]
        checks[f"{name}, no reads in one group"] = {
            "bins": int(single.sum()),
            "outside": int((~good).sum()),
            "outside in genes without any read in that group": int((~good & silent[single]).sum()),
            "passed": bool(good.all()) if single.any() else None,
        }
    notes["fits that failed in R"] = meta["failed_fits"]
    notes["bins missing in R outside genes with empty bins"] = sorted(set(failed))
    return checks, notes


def expression(counts, genes, samples, table, meta, expected):
    """Fitted means that plot_deu draws, against those of plotDEXSeq."""
    result = test_deu(
        counts, genes, samples.condition, dispersions=table.dispersion.fillna(1).clip(1e-8)
    )
    usage, used, levels, _ = group_usage(result)
    ours = pd.DataFrame(np.exp(usage.log_expression).T, index=counts.index[used], columns=levels)
    tested, _, affected = empty_bins(counts, genes, samples.condition)
    bins = counts.index[tested & ~affected]
    expected = expected.reindex(bins)[levels]
    difference = (ours.loc[bins] - expected).abs().max(axis=1)
    return {"fitted expression": judge(difference, 1e-6 + 1e-6 * expected.min(axis=1))}


def whole_run(counts, genes, samples, table, meta):
    covariates = samples.drop(columns="condition")
    result = test_deu(
        counts,
        genes,
        samples.condition,
        covariates=covariates if covariates.shape[1] else None,
    )
    ours = estimate_fold_changes(result, max_rows=meta["rows"])
    tested, _, affected = empty_bins(counts, genes, samples.condition)
    usual = tested & ~affected
    name = next(n for n in ours.columns if n.startswith("log2fold_"))
    actual, expected = ours[name][usual], table[name][usual]
    far = int(((actual - expected).abs() > 1e-3).sum())
    signs = int(((expected.abs() > 0.01) & (np.sign(actual) != np.sign(expected))).sum())
    odds = result.table.log2_usage_odds_ratio[usual]
    checks = {
        "whole run": {
            "bins": int(usual.sum()),
            "beyond 0.001": far,
            "largest": float((actual - expected).abs().max()),
            "other sign": signs,
            "passed": bool(far <= 0.01 * usual.sum() and signs == 0),
        }
    }
    notes = {
        "odds ratio with the other sign than DEXSeq's fold change": int(
            (np.sign(odds) != np.sign(expected)).sum()
        ),
        "of these, called at 0.1": int(
            ((np.sign(odds) != np.sign(expected)) & (result.table.padj[usual] < 0.1)).sum()
        ),
    }
    return checks, notes


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("reference", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("data", type=Path, nargs="+")
    args = parser.parse_args()
    args.output.mkdir(parents=True)
    report: dict = {}
    lines = ["# Exon fold changes compared with DEXSeq", ""]
    lines += ["Made by compare.py. The limits are in docs/output-protocol.md.", ""]
    for path in sorted(args.reference.glob("*.json")):
        run = load(args.data, args.reference, path.stem)
        checks, notes = same_inputs(*run)
        if path.stem in FROM_COUNTS:
            more, further = whole_run(*run)
            checks |= more
            notes |= further
        drawn = args.reference / f"{path.stem.removesuffix('condition')}expression.csv"
        if drawn.exists():
            checks |= expression(*run, pd.read_csv(drawn, index_col="bin"))
        report[path.stem] = {"checks": checks, "notes": notes, "R": run[-1]}
        lines += [f"## {path.stem}", "", "| Check | Result | Measured |", "| --- | --- | --- |"]
        for name, check in checks.items():
            verdict = {True: "pass", False: "**fail**", None: "not judged"}[check["passed"]]
            measured = ", ".join(
                f"{k} {v:.3g}" if isinstance(v, float) else f"{k} {v}"
                for k, v in check.items()
                if k != "passed" and v is not None
            )
            lines.append(f"| {name} | {verdict} | {measured} |")
        lines += ["", *(f"- {name}: {value}" for name, value in notes.items() if value), ""]
    (args.output / "report.json").write_text(json.dumps(report, indent=1) + "\n")
    (args.output / "report.md").write_text("\n".join(lines))
    failures = [
        f"{run}: {name}"
        for run, part in report.items()
        for name, check in part["checks"].items()
        if check["passed"] is False
    ]
    print("\n".join(failures) or "All judged limits pass")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
