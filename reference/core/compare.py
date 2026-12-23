"""Compare Exonara with the DEXSeq results of fit.R, as docs/core-protocol.md says.

Usage: python reference/core/compare.py DATA_DIR R_DIR NEW_OUTPUT_DIR [NAME ...]

Without names, every data set with R results is compared. Writes report.json and
report.md and exits 1 if any judged limit fails. That includes the known failure of the
fallback optimizer on fallback.csv; use NAME to leave it out.
"""

import argparse
import hashlib
import json
import platform
import sys
import time
import warnings
from contextlib import contextmanager
from pathlib import Path
from unittest.mock import patch

import numpy as np
import pandas as pd
import scipy

import exonara
from exonara import _fit, model, test_deu

MEAN = {"fit_type": "mean", "independent_filtering": False}


def load(data, reference, name):
    """Inputs of test_deu, R's table and R's fitted values for one data set."""
    text = {"gene": str, "feature": str}
    counts = pd.read_csv(data / f"{name}-counts.csv", dtype=text)
    genes = counts.pop("gene")
    index = genes + ":" + counts.pop("feature")
    samples = pd.read_csv(data / f"{name}-samples.csv", index_col="sample")
    if not counts.columns.equals(samples.index):
        raise ValueError("Samples differ between the counts and the sample table")
    bins = pd.read_csv(
        reference / f"{name}-bins.csv", dtype=text, keep_default_na=False, na_values="NA"
    )
    if not index.equals(bins.gene + ":" + bins.feature):
        raise ValueError("Bins differ between the counts and the R results")
    inputs = {
        "counts": counts.set_axis(index),
        "gene_ids": genes.set_axis(index),
        "condition": samples.pop("condition"),
        "covariates": samples if samples.shape[1] else None,
    }
    meta = json.loads((reference / f"{name}.json").read_text())
    q = pd.read_csv(reference / f"{name}-genes.csv", dtype={"gene": str}, index_col="gene").qvalue
    return inputs, bins.set_axis(index), q, meta


@contextmanager
def raw_from(values):
    """Continue from given raw dispersions but keep Exonara's fitted means."""
    original = model.raw_dispersion
    position = 0

    def replaced(y, *args):
        nonlocal position
        estimate = original(y, *args)
        estimate.dispersion = values[position : position + y.shape[1]].copy()
        position += y.shape[1]
        return estimate

    with patch.object(model, "raw_dispersion", replaced):
        yield
    if position != len(values):
        raise ValueError("Not every supplied dispersion was used")


@contextmanager
def optimized_bins(found):
    """Record which tested bins needed the fallback optimizer in the final test."""
    original = model.likelihood_ratio

    def recorded(*args):
        result = original(*args)
        found.append(result.optimized)
        return result

    with patch.object(model, "likelihood_ratio", recorded):
        yield


def quietly(inputs, **options):
    """Run without the trend warning, which the report states in words."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        return test_deu(**inputs, **options)


def outside(actual, expected, absolute, relative):
    """Finite pairs that differ by more than the limit, and whether missing values agree."""
    actual, expected = np.asarray(actual, float), np.asarray(expected, float)
    with np.errstate(invalid="ignore"):
        beyond = np.abs(actual - expected) > absolute + relative * np.abs(expected)
    return beyond, bool((np.isnan(actual) == np.isnan(expected)).all())


def largest(actual, expected):
    difference = np.abs(np.asarray(actual, float) - np.asarray(expected, float))
    return float(np.nanmax(difference)) if np.isfinite(difference).any() else 0.0


def judge(actual, expected, absolute, relative):
    if not len(actual):
        return {"outside": 0, "passed": None}
    beyond, same = outside(actual, expected, absolute, relative)
    return {
        "outside": int(beyond.sum()),
        "largest": largest(actual, expected),
        "same_missing": same,
        "passed": bool(same and not beyond.any()),
    }


def failed(check):
    """A check without any bin to judge has neither passed nor failed."""
    return check["passed"] is False


def first(value):
    """Undo jsonlite's one-element lists."""
    return value[0] if isinstance(value, list) and len(value) == 1 else value


def same_inputs(inputs, bins, meta):
    """Start each step from R's own values."""
    checks = {}
    found = []
    final = bins.dispersion.fillna(1.0)
    with optimized_bins(found):
        table = test_deu(**inputs, dispersions=final.clip(1e-8)).table
    fallback = np.zeros(len(bins), dtype=bool)
    fallback[np.flatnonzero(table.stat.notna())] = np.concatenate(found)
    usual = ~fallback
    checks["statistic"] = judge(table.stat[usual], bins.stat[usual], 1e-5, 1e-5)
    checks["statistic, fallback optimizer"] = judge(
        table.stat[fallback], bins.stat[fallback], 1e-3, 1e-3
    )
    clear = usual & (bins.stat >= 0.01).to_numpy()
    checks["p-value"] = judge(table.pvalue[clear], bins.pvalue[clear], 1e-4, 1e-4)
    raw = bins.raw[bins.tested].to_numpy()
    for arm, r, prefix in (("default", meta["default"], ""), ("mean", meta["mean"], "mean_")):
        if first(r["fit_type"]) == "local":
            continue
        with raw_from(raw):
            result = quietly(inputs, **(MEAN if arm == "mean" else {}))
        trend = result.diagnostics["dispersion_trend"]
        ours = [trend] if arm == "mean" else list(trend.values())
        coefficients = r["coefficients"]
        theirs = coefficients if isinstance(coefficients, list) else list(coefficients.values())
        checks[f"trend, {arm}"] = judge(ours, theirs, 0, 1e-6)
        prior = result.diagnostics["prior_variance"]
        checks[f"prior variance, {arm}"] = judge([prior], [first(r["prior"])], 0, 1e-6)
        table = result.table
        checks[f"final dispersion, {arm}"] = judge(
            table.dispersion, bins[prefix + "dispersion"], 1e-6, 1e-3
        )
        flags = bins[prefix + "outlier"].fillna(False).astype(bool)
        differ = int((table.dispersion_outlier != flags).sum())
        checks[f"outlier flags, {arm}"] = {"outside": differ, "passed": differ == 0}
        if arm == "default":
            for check, value in whole_run(result, bins, "", r).items():
                checks[f"{check}, R's raw dispersions"] = value
            with raw_from(raw):
                strict = quietly(inputs, alpha=0.05).table
            missing = strict.padj.isna() == bins.padj_05.isna()
            checks["missing adjusted p-values, alpha 0.05"] = {
                "outside": int((~missing).sum()),
                "passed": bool(missing.all()),
            }
            checks["calls at 0.05, alpha 0.05"] = compare_calls(strict, bins.padj_05, 0.05)
    return checks, int(fallback.sum())


def compare_calls(table, padj, level):
    ours, theirs = table.padj < level, padj < level
    return {
        "python": int(ours.sum()),
        "r": int(theirs.sum()),
        "shared": int((ours & theirs).sum()),
        "differing": [
            {"bin": str(i), "python": table.padj[i], "r": padj[i]}
            for i in table.index[ours != theirs]
        ],
        "passed": bool((ours == theirs).all()),
    }


def whole_run(result, bins, prefix, r):
    """Tested bins, missing values and calls from counts alone."""
    table = result.table
    padj = bins[prefix + "padj"]
    return {
        "tested bins": {
            "python": int(table.pvalue.notna().sum()),
            "r": int(bins[prefix + "pvalue"].notna().sum()),
            "passed": bool((table.pvalue.notna() == bins[prefix + "pvalue"].notna()).all()),
        },
        "missing adjusted p-values": {
            "python": int(table.padj.isna().sum()),
            "r": int(padj.isna().sum()),
            "passed": bool((table.padj.isna() == padj.isna()).all()),
        },
        "trend type": {
            "python": result.diagnostics["dispersion_fit"],
            "r": first(r["fit_type"]),
            "passed": result.diagnostics["dispersion_fit"] == first(r["fit_type"]),
        },
        "calls at 0.1": compare_calls(table, padj, 0.1),
        "calls at 0.05": compare_calls(table, padj, 0.05),
    }


def differences(table, bins, prefix):
    def ratio(ours, theirs):
        return largest(np.log(ours), np.log(theirs))

    names = {key: bins[prefix + key] for key in ("dispersion", "pvalue", "padj")}
    raw, _ = outside(table.dispersion_raw, bins.raw.where(bins.tested), 1e-6, 1e-4)
    final, _ = outside(table.dispersion, names["dispersion"], 1e-6, 1e-4)
    return {
        "raw_outside": int(raw.sum()),
        "raw_log_ratio": ratio(table.dispersion_raw, bins.raw.where(bins.tested)),
        "final_outside": int(final.sum()),
        "final_log_ratio": ratio(table.dispersion, names["dispersion"]),
        "pvalue": largest(table.pvalue, names["pvalue"]),
        "padj": largest(table.padj, names["padj"]),
    }


def invariances(inputs, default):
    """Changes that must not matter: the batch size, and the zero of a numeric covariate."""
    checks = {}
    # Single bins would take too long on a full table.
    for size in (1, 7, 1000) if len(default.table) < 5000 else (1000,):
        with patch.object(_fit, "BATCH_SIZE", size):
            result = quietly(inputs)
        same = result.table.equals(default.table)
        same &= result.gene_qvalues.equals(default.gene_qvalues)
        checks[f"identical in batches of {size}"] = {"passed": bool(same)}
    covariates = inputs["covariates"]
    if covariates is not None and len(covariates.select_dtypes("number").columns):
        numbers = covariates.select_dtypes("number") + 2018
        moved = quietly(inputs | {"covariates": covariates.assign(**numbers)}).table
        check = judge(moved.stat, default.table.stat, 1e-6, 1e-6)
        same = (moved.padj < 0.1).equals(default.table.padj < 0.1)
        same &= moved.padj.isna().equals(default.table.padj.isna())
        checks["2018 added to numeric covariates"] = check | {
            "passed": bool(check["passed"] and same)
        }
    return checks


def fallback_data(path):
    """The limit for the fallback optimizer on the test data of fallback.R."""
    table = pd.read_csv(path)
    samples = [f"s{i}" for i in range(1, 7)]
    others = table.groupby("gene")[samples].transform("sum") - table[samples]
    tested = table.stat.notna()
    y = np.hstack((table[samples], others))[tested].T.astype(float)
    r = table[tested]
    full = _fit.BlockDesign(np.array([[0, 0, 0, 1, 1, 1.0]]).T)
    reduced = _fit.BlockDesign(np.empty((6, 0)))
    ours = _fit.likelihood_ratio(y, full, reduced, np.zeros(12), r.dispersion.to_numpy())
    settled = r.full_converged.astype(bool) & r.reduced_converged.astype(bool)
    settled = settled.to_numpy() & ours.converged
    checks = {}
    for name, chosen in (("all", ours.optimized), ("settled", ours.optimized & settled)):
        check = judge(ours.statistic[chosen], r.stat[chosen], 1e-3, 1e-3)
        checks[name] = {"bins": int(chosen.sum())} | check
    return checks


def compare(data, reference, name):
    inputs, bins, r_genes, meta = load(data, reference, name)
    report = {"bins": len(bins), "samples": len(inputs["condition"])}
    started = time.process_time()
    default = quietly(inputs)
    seconds = time.process_time() - started
    sizes = pd.Series(meta["size_factors"])[default.size_factors.index]
    checks, fallback = same_inputs(inputs, bins, meta)
    checks["size factors"] = judge(default.size_factors, sizes, 0, 1e-12)
    report["same_inputs"] = checks
    report["invariances"] = invariances(inputs, default)
    local = first(meta["default"]["fit_type"]) == "local"
    report["default"] = whole_run(default, bins, "", meta["default"])
    ours, theirs = default.gene_qvalues < 0.1, r_genes < 0.1
    called, expected = set(ours.index[ours]), set(theirs.index[theirs])
    report["default"]["gene calls at 0.1"] = {
        "python": len(called),
        "r": len(expected),
        "shared": len(called & expected),
        "differing": sorted(called ^ expected),
        "largest": largest(default.gene_qvalues.reindex(r_genes.index), r_genes),
        "passed": called == expected and set(default.gene_qvalues.index) == set(r_genes.index),
    }
    report["default_judged"] = not local
    mean = quietly(inputs, **MEAN)
    report["mean"] = whole_run(mean, bins, "mean_", meta["mean"])
    numbers = {"default": differences(default.table, bins, "")}
    numbers["mean"] = differences(mean.table, bins, "mean_")
    limit = int(0.01 * bins.tested.sum())
    path = reference / f"{name}-reordered.csv"
    if path.exists():
        moved = pd.read_csv(path)
        worst = moved.drop(columns="order").max()
        numbers["R reordered"] = {
            key: worst[key].item() for key in numbers["default"] if key in worst
        }
        report["orderings"] = len(moved)
        report["r_reordered_calls"] = {
            "orderings_with_other_calls": int((moved.calls_differ > 0).sum()),
            "orderings_with_other_missing": int((moved.missing_differs > 0).sum()),
            "calls_differ": int(worst.calls_differ),
            "missing_differs": int(worst.missing_differs),
            "gene_qvalue": worst.gene_qvalue.item(),
        }
        limit = max(limit, int(worst.raw_outside))
        report["larger_than_r"] = [
            key
            for key, value in numbers["default"].items()
            if not local and value > numbers["R reordered"][key]
        ]
    report["differences"] = numbers
    report["raw dispersions"] = {
        "outside": numbers["default"]["raw_outside"],
        "limit": limit,
        "passed": numbers["default"]["raw_outside"] <= limit,
    }
    report["bins_by_fallback_optimizer"] = fallback
    report["status"] = default.diagnostics["status_counts"]
    report["cpu_seconds"] = {"python": round(seconds, 1)}
    report["cpu_seconds"]["r"] = round(sum(meta["default"]["cpu"].values()), 1)
    judged = [*checks.values(), *report["mean"].values(), report["raw dispersions"]]
    judged += report["invariances"].values()
    if not local:
        judged += report["default"].values()
    report["passed"] = not any(failed(check) for check in judged)
    return report


def source_hash():
    """One hash over the installed package, because the version may not have changed yet."""
    files = sorted(Path(exonara.__file__).parent.glob("*.*"))
    return hashlib.sha256(b"".join(file.read_bytes() for file in files)).hexdigest()


def plain(value):
    if isinstance(value, dict):
        return {str(k): plain(v) for k, v in value.items()}
    if isinstance(value, list | tuple):
        return [plain(v) for v in value]
    if isinstance(value, np.generic):
        value = value.item()
    return None if isinstance(value, float) and not np.isfinite(value) else value


def markdown(report):
    versions = report["versions"]
    lines = [
        "# Batched core against DEXSeq",
        "",
        "Written by `reference/core/compare.py` with the limits in `docs/core-protocol.md`.",
        f"DEXSeq {versions['DEXSeq']}, DESeq2 {versions['DESeq2']}, R {versions['R']}; Exonara "
        f"{versions['exonara']} (source {versions['exonara_source_sha256'][:12]}), Python "
        f"{versions['python']}, NumPy {versions['numpy']}, SciPy "
        f"{versions['scipy']}, pandas {versions['pandas']}.",
        "",
        "| Data | Result | Tested, Python / R | Calls at 0.1, Python / R / shared "
        "| Gene calls | CPU s, Python / R |",
        "| --- | --- | ---: | ---: | ---: | ---: |",
    ]
    for name, data in report["data"].items():
        default = data["default"]
        calls, genes = default["calls at 0.1"], default["gene calls at 0.1"]
        note = "" if data["default_judged"] else " (R used a local trend, not judged)"
        cpu = data["cpu_seconds"]
        lines.append(
            f"| {name} | {'PASS' if data['passed'] else 'FAIL'} "
            f"| {default['tested bins']['python']:,} / {default['tested bins']['r']:,} "
            f"| {calls['python']} / {calls['r']} / {calls['shared']}{note} "
            f"| {genes['python']} / {genes['r']} / {genes['shared']} "
            f"| {cpu['python']} / {cpu['r']} |"
        )
    for name, data in report["data"].items():
        lines += ["", f"## {name}", ""]
        groups = {
            "same inputs": data["same_inputs"],
            "defaults": data["default"],
            "mean trend, no filtering": data["mean"],
            "raw search": {"raw dispersions": data["raw dispersions"]},
            "invariance": data["invariances"],
        }
        for group, checks in groups.items():
            for check, value in checks.items():
                if not failed(value):
                    continue
                judged = data["default_judged"] or group != "defaults"
                detail = {k: v for k, v in value.items() if k != "passed"}
                lines.append(f"- {'FAIL' if judged else 'not judged'}: {group}, {check}: {detail}")
        lines += [
            "| Largest difference from R | Raw outside | Raw, log | Final outside | Final, log "
            "| p | Adjusted p |",
            "| --- | ---: | ---: | ---: | ---: | ---: | ---: |",
        ]
        if lines[-3] != "":
            lines.insert(-2, "")
        for arm, values in data["differences"].items():
            shown = " | ".join(
                f"{v:.0f}" if key.endswith("_outside") else f"{v:.2g}" for key, v in values.items()
            )
            lines.append(f"| {arm} | {shown} |")
        lines += ["", f"Statuses: {data['status']}."]
        fallback = data["bins_by_fallback_optimizer"]
        used = f"{fallback} bins" if fallback else "no bins, so its limit is not judged"
        lines.append(f"Fallback optimizer: {used}.")
        moved = data.get("r_reordered_calls")
        if moved and (moved["calls_differ"] or moved["missing_differs"]):
            lines.append(
                f"**DEXSeq's own calls at 0.1 change in {moved['orderings_with_other_calls']} of "
                f"{data['orderings']} reordered runs**: up to {moved['calls_differ']} exon calls "
                f"and {moved['missing_differs']} missing adjusted p-values, and gene q-values by "
                f"up to {moved['gene_qvalue']:.2g}."
            )
        elif moved:
            lines.append(
                f"DEXSeq's calls stay the same in all {data['orderings']} reordered runs."
            )
        if data.get("larger_than_r"):
            named = ", ".join(data["larger_than_r"])
            lines.append(f"Larger than in {data['orderings']} reordered R runs: {named}.")
    if "fallback_test_data" in report:
        lines += ["", "## Fallback optimizer on its own test data", ""]
        for group, check in report["fallback_test_data"].items():
            lines.append(
                f"- {'FAIL' if failed(check) else 'PASS'}: {group}, {check['outside']} of "
                f"{check['bins']} statistics outside, largest difference {check['largest']:.2g}"
            )
    if report["peak_memory_mb"]:
        lines += ["", f"Peak memory of the whole comparison: {report['peak_memory_mb']} MB."]
    return "\n".join([*lines, ""])


def peak_memory_mb():
    """Peak memory of this process, or None on Windows, which has no such module."""
    try:
        import resource
    except ImportError:
        return None
    unit = 1024**2 if sys.platform == "darwin" else 1024
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss // unit


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("data", type=Path)
    parser.add_argument("reference", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("names", nargs="*")
    args = parser.parse_args(argv)
    names = args.names or sorted(p.stem for p in args.reference.glob("*.json"))
    report = {"data": {name: compare(args.data, args.reference, name) for name in names}}
    meta = json.loads((args.reference / f"{names[0]}.json").read_text())
    extra = args.reference / "fallback.csv"
    if not args.names and extra.exists():
        report["fallback_test_data"] = fallback_data(extra)
    report["versions"] = {key: meta[key] for key in ("R", "DEXSeq", "DESeq2")} | {
        "exonara": exonara.__version__,
        "exonara_source_sha256": source_hash(),
        "python": platform.python_version(),
        "numpy": np.__version__,
        "scipy": scipy.__version__,
        "pandas": pd.__version__,
    }
    report["peak_memory_mb"] = peak_memory_mb()
    report = plain(report)
    args.output.mkdir(parents=True)
    (args.output / "report.json").write_text(json.dumps(report, indent=1) + "\n")
    (args.output / "report.md").write_text(markdown(report))
    for name, data in report["data"].items():
        print(name, "PASS" if data["passed"] else "FAIL")
    checks = report.get("fallback_test_data", {})
    for name, check in checks.items():
        print(f"fallback optimizer, {name} bins", "FAIL" if failed(check) else "PASS")
    passed = all(data["passed"] for data in report["data"].values())
    return int(not passed or any(failed(check) for check in checks.values()))


if __name__ == "__main__":
    sys.exit(main())
