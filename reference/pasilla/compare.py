"""Compare Exonara with a pinned DEXSeq run on the prepared Pasilla bins.

Usage: python reference/pasilla/compare.py INPUT_DIR R_DIR NEW_OUTPUT_DIR

INPUT_DIR is written by reference/check_pasilla.py and R_DIR by
reference/pasilla/generate.R. The fixed and estimated arms are judged
separately with the budgets frozen in docs/pasilla-protocol.md. The script
writes report.json, report.md and the Python per-bin tables, and exits 1 if
either arm fails. All p-value adjustment is exon-level BH; no gene-level
inference is made.
"""

import argparse
import hashlib
import json
import platform
import sys
from contextlib import contextmanager
from pathlib import Path
from unittest.mock import patch

import numpy as np
import pandas as pd
import scipy

import exonara
from exonara import model, test_deu

ROOT = Path(__file__).resolve().parents[2]
ALPHA = 0.05
FIXED_DISPERSION = 0.2
PRIOR_VARIANCE = 0.25
# (absolute, relative to R) budgets from docs/pasilla-protocol.md.
BUDGETS = {
    "fixed": {
        "size_factor": (1e-12, 1e-12),
        "dispersion": (0.0, 0.0),
        "stat": (1e-6, 1e-5),
        "pvalue": (2e-6, 1e-5),
        "padj": (1e-5, 1e-4),
    },
    "estimated": {
        "size_factor": (1e-12, 1e-12),
        "dispersion": (1e-6, 1e-4),
        "stat": (1e-4, 1e-4),
        "pvalue": (3e-6, 1e-4),
        "padj": (1e-5, 1e-4),
    },
}
# Dispersion components reported for the estimated arm but not separately gated.
DIAGNOSTIC = {"dispersion_raw": "raw", "dispersion_trend": "trend"}
COLUMNS = {"dispersion": "dispersion", "stat": "stat", "pvalue": "pvalue", "padj": "padj"}


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def load_input(folder):
    counts = pd.read_csv(folder / "counts.csv", index_col="feature_id")
    genes = counts.pop("gene_id")
    condition = pd.read_csv(folder / "samples.csv", index_col="sample_id").condition
    if not counts.columns.equals(condition.index):
        raise ValueError("Sample columns and labels differ")
    return counts, genes, condition


def align(table, reference):
    """Return R rows indexed like the Python table, or fail on any ID mismatch."""
    ids = reference.feature_id
    if not ids.is_unique:
        raise ValueError("Duplicate bin IDs in the R output")
    if len(ids) != len(table) or not (ids.to_numpy() == table.index.to_numpy()).all():
        raise ValueError("Bin IDs or order differ between implementations")
    if not (reference.gene_id.to_numpy() == table.gene_id.to_numpy()).all():
        raise ValueError("Gene mapping differs between implementations")
    prefix = ids.str.split(":").str[0]
    if not (prefix.to_numpy() == reference.gene_id.to_numpy()).all():
        raise ValueError("Bin ID prefix differs from its gene ID")
    return reference.set_index("feature_id")


def bh(pvalues):
    """Independent BH step-up over finite p-values, for consistency checks."""
    p = np.asarray(pvalues, dtype=float)
    out = np.full(p.shape, np.nan)
    finite = np.flatnonzero(np.isfinite(p))
    order = finite[np.argsort(p[finite], kind="mergesort")]
    m = len(order)
    if m:
        scaled = p[order] * m / np.arange(1, m + 1)
        out[order] = np.minimum(1.0, np.minimum.accumulate(scaled[::-1])[::-1])
    return out


def endpoint(actual, expected, budget, ids, stats=None):
    """Summarize differences between two aligned float vectors against R."""
    actual = np.asarray(actual, dtype=float)
    expected = np.asarray(expected, dtype=float)
    both = np.isfinite(actual) & np.isfinite(expected)
    delta = np.abs(actual - expected)
    nonzero = both & (expected != 0)
    relative = np.full(delta.shape, np.nan)
    relative[nonzero] = delta[nonzero] / np.abs(expected[nonzero])
    summary = {
        "compared": int(both.sum()),
        "missing_mismatch": int((np.isfinite(actual) != np.isfinite(expected)).sum()),
        "max_absolute_error": float(delta[both].max()) if both.any() else None,
        "max_relative_error": float(np.nanmax(relative)) if nonzero.any() else None,
    }
    if budget is not None:
        absolute, rel = budget
        outside = both & (delta > absolute + rel * np.abs(expected))
        summary.update(
            absolute_budget=absolute,
            relative_budget=rel,
            outside=int(outside.sum()),
            worst=[
                {
                    "feature_id": str(ids[i]),
                    "python": float(actual[i]),
                    "r": float(expected[i]),
                    **(
                        {}
                        if stats is None
                        else {"python_stat": float(stats[0][i]), "r_stat": float(stats[1][i])}
                    ),
                }
                for i in np.flatnonzero(outside)[np.argsort(-delta[outside], kind="stable")][:10]
            ],
        )
    return summary


@contextmanager
def search_recorder(flags):
    """Record, per estimated bin, whether the raw or MAP search used the grid."""
    raw_search, grid = model._raw_dispersion, model._dispersion_grid
    current = {}

    def raw(*args):
        current.clear()
        current["raw_grid"] = False
        result = raw_search(*args)
        flags["raw_grid"].append(current["raw_grid"])
        return result

    def recorded_grid(y, x, mu, maximum, prior_mean=None, prior_variance=None):
        if prior_mean is None:
            current["raw_grid"] = True
        else:
            flags["map_grid"].append(len(flags["map_calls"]) - 1)
        return grid(y, x, mu, maximum, prior_mean, prior_variance)

    def map_search(*args):
        result = search(*args)
        if len(args) > 4 and args[4] is not None:
            flags["map_calls"].append(result[1])
        return result

    search = model._dispersion_line_search
    with (
        patch.object(model, "_raw_dispersion", raw),
        patch.object(model, "_dispersion_grid", recorded_grid),
        patch.object(model, "_dispersion_line_search", map_search),
    ):
        yield


def run_python(counts, genes, condition):
    fixed = test_deu(counts, genes, condition, dispersions=FIXED_DISPERSION)
    flags = {"raw_grid": [], "map_grid": [], "map_calls": []}
    with search_recorder(flags):
        estimated = test_deu(counts, genes, condition, prior_variance=PRIOR_VARIANCE)
    eligible = np.flatnonzero(estimated.table.dispersion_raw.notna())
    if len(flags["raw_grid"]) != len(estimated.table) or len(eligible) != len(estimated.table):
        raise ValueError("Expected one raw dispersion search per bin")
    grid = np.zeros(len(estimated.table), dtype=bool)
    grid[np.asarray(flags["map_grid"], dtype=int)] = True
    searches = {
        "raw_grid": np.asarray(flags["raw_grid"]),
        "map_grid": grid,
    }
    return fixed, estimated, searches


def r_counts(ref, arm):
    """Classify R rows from its own output, independently of Python statuses."""
    counts = {
        "finite_pvalues": int(ref.pvalue.notna().sum()),
        "missing_pvalues": int(ref.pvalue.isna().sum()),
        "exon_or_others_zero": int(ref.exon_or_others_zero.sum()),
        "all_zero_flag": int(ref.all_zero.sum()),
        "full_fit_not_converged": int((~ref.full_converged.astype(bool)).sum()),
        "reduced_fit_not_converged": int((~ref.reduced_converged.astype(bool)).sum()),
        "min_fitted_mean_below_0_5": int((ref.min_fitted_mean < 0.5).sum()),
    }
    if arm == "estimated":
        grid = ((ref.raw_iterations == 1) | (ref.raw_iterations >= 100)) & (ref.raw > 1e-7)
        counts.update(
            raw_search_grid_fallback_inferred=int(grid.sum()),
            map_search_grid_fallback_inferred=int((ref.map_iterations >= 100).sum()),
            final_dispersion_above_8=int((ref.dispersion > 8).sum()),
        )
    return counts


def calls(table, ref, ids):
    python = (table.padj < ALPHA).to_numpy()
    r = (ref.padj < ALPHA).to_numpy()

    def listing(mask):
        return [
            {
                "feature_id": str(ids[i]),
                "python_padj": float(table.padj.iloc[i]),
                "r_padj": float(ref.padj.iloc[i]),
            }
            for i in np.flatnonzero(mask)
        ]

    return {
        "alpha": ALPHA,
        "python_discoveries": int(python.sum()),
        "r_discoveries": int(r.sum()),
        "shared_discoveries": int((python & r).sum()),
        "python_only": listing(python & ~r),
        "r_only": listing(r & ~python),
        "identical_sets": bool((python == r).all()),
    }


def compare_arm(arm, result, ref, r_sizes, searches=None):
    table = result.table
    ref = align(table, ref)
    ids = table.index.to_numpy()
    budgets = BUDGETS[arm]
    sizes = endpoint(
        result.size_factors.to_numpy(),
        r_sizes.loc[result.size_factors.index].to_numpy(),
        budgets["size_factor"],
        result.size_factors.index.to_numpy(),
    )
    endpoints = {"size_factor": sizes}
    for column, r_column in COLUMNS.items():
        endpoints[column] = endpoint(
            table[column],
            ref[r_column],
            budgets[column],
            ids,
            (table.stat.to_numpy(), ref.stat.to_numpy()),
        )
    if arm == "estimated":
        for column, r_column in DIAGNOSTIC.items():
            endpoints[column] = endpoint(table[column], ref[r_column], (1e-6, 1e-4), ids)
            endpoints[column]["gated"] = False
    python_ok = (table.status == "ok").to_numpy()
    status_match = python_ok == ref.pvalue.notna().to_numpy()
    missing_match = table.pvalue.isna().to_numpy() == ref.pvalue.isna().to_numpy()
    bh_python = bh(table.pvalue)
    bh_r = bh(ref.pvalue)
    report = {
        "bins": len(table),
        "python_status_counts": {str(k): int(v) for k, v in table.status.value_counts().items()},
        "r_counts": r_counts(ref, arm),
        "status_mismatches": int((~status_match).sum()),
        "missingness_mismatches": int((~missing_match).sum()),
        "endpoints": endpoints,
        "bh_consistency": {
            "python_max_recomputed_error": float(np.nanmax(np.abs(bh_python - table.padj))),
            "r_max_recomputed_error": float(np.nanmax(np.abs(bh_r - ref.padj))),
            "r_padj_on_python_finite_family": int(np.isfinite(bh_r).sum()),
        },
        "rejections": calls(table, ref, ids),
        "diagnostics": {
            k: (float(v) if isinstance(v, np.floating) else v)
            for k, v in result.diagnostics.items()
            if k != "status_counts"
        },
    }
    gates = {
        "size_factor": sizes["outside"] == 0,
        "status_and_missingness": bool(status_match.all() and missing_match.all()),
        "rejection_sets": report["rejections"]["identical_sets"],
    }
    for column in COLUMNS:
        gates[column] = endpoints[column]["outside"] == 0 and (
            endpoints[column]["missing_mismatch"] == 0
        )
    if arm == "estimated":
        outlier = table.dispersion_outlier.to_numpy() != ref.outlier.astype(bool).to_numpy()
        report["outlier_flags"] = {
            "python": int(table.dispersion_outlier.sum()),
            "r": int(ref.outlier.astype(bool).sum()),
            "mismatches": int(outlier.sum()),
        }
        gates["outlier_flags"] = not outlier.any()
        python_grid = searches["raw_grid"]
        r_grid = ((ref.raw_iterations == 1) | (ref.raw_iterations >= 100)).to_numpy() & (
            ref.raw > 1e-7
        ).to_numpy()
        tol = np.abs(table.dispersion_raw - ref.raw) > 1e-6 + 1e-4 * np.abs(ref.raw)
        tol_final = np.abs(table.dispersion - ref.dispersion) > 1e-6 + 1e-4 * np.abs(
            ref.dispersion
        )
        tol, tol_final = tol.to_numpy(), tol_final.to_numpy()
        report["search_paths"] = {
            "python_raw_grid_fallback": int(python_grid.sum()),
            "python_map_grid_fallback": int(searches["map_grid"].sum()),
            "r_raw_grid_fallback_inferred": int(r_grid.sum()),
            "raw_grid_disagreements": int((python_grid != r_grid).sum()),
            "raw_outside_budget": int(tol.sum()),
            "raw_outside_with_python_grid": int((tol & python_grid).sum()),
            "raw_outside_with_r_grid": int((tol & r_grid).sum()),
            "raw_outside_with_either_grid": int((tol & (python_grid | r_grid)).sum()),
            "final_outside_with_raw_outside": int((tol_final & tol).sum()),
            "raw_grid_disagreement_bins": [
                {
                    "feature_id": str(ids[i]),
                    "python_grid": bool(python_grid[i]),
                    "r_iterations": int(ref.raw_iterations.iloc[i]),
                    "python_raw": float(table.dispersion_raw.iloc[i]),
                    "r_raw": float(ref.raw.iloc[i]),
                }
                for i in np.flatnonzero(python_grid != r_grid)
            ],
            "raw_outside_bins": [
                {
                    "feature_id": str(ids[i]),
                    "python_raw": float(table.dispersion_raw.iloc[i]),
                    "r_raw": float(ref.raw.iloc[i]),
                    "python_grid": bool(python_grid[i]),
                    "r_iterations": int(ref.raw_iterations.iloc[i]),
                }
                for i in np.flatnonzero(tol)[:50]
            ],
        }
        report["conditional_on_failed_dispersion_gate"] = not gates["dispersion"]
    report["gates"] = gates
    report["passed"] = bool(all(gates.values()))
    return report


def jsonable(value):
    if isinstance(value, dict):
        return {str(k): jsonable(v) for k, v in value.items()}
    if isinstance(value, list | tuple):
        return [jsonable(v) for v in value]
    if isinstance(value, np.bool_ | bool):
        return bool(value)
    if isinstance(value, np.integer):
        return int(value)
    if isinstance(value, np.floating | float):
        return None if not np.isfinite(value) else float(value)
    return value


def markdown(report):
    lines = [
        "# Pasilla exon-bin comparison",
        "",
        "Generated by `reference/pasilla/compare.py` from the protocol in",
        "`docs/pasilla-protocol.md`. Exon-level BH only; no gene-level inference.",
        "",
        f"Input: {report['input']['bins']} bins, {report['input']['genes']} genes, "
        f"samples {', '.join(report['input']['samples'])} "
        f"(condition {report['input']['condition']}).",
        f"R {report['r']['R']}, DEXSeq {report['r']['packages']['DEXSeq']['version']} "
        f"({report['r']['packages']['DEXSeq']['git_last_commit']}), DESeq2 "
        f"{report['r']['packages']['DESeq2']['version']} "
        f"({report['r']['packages']['DESeq2']['git_last_commit']}).",
        f"Exonara {report['python']['exonara']}, Python {report['python']['python']}, "
        f"NumPy {report['python']['numpy']}, SciPy {report['python']['scipy']}, "
        f"pandas {report['python']['pandas']}.",
        "",
        "| Arm | Result |",
        "| --- | --- |",
    ]
    for arm, data in report["arms"].items():
        lines.append(f"| {arm} | {'PASS' if data['passed'] else 'FAIL'} |")
    for arm, data in report["arms"].items():
        lines += [
            "",
            f"## {arm.capitalize()} arm",
            "",
            "| Endpoint | Compared | Outside | Budget (abs + rel) | Max abs | Max rel |",
            "| --- | ---: | ---: | --- | ---: | ---: |",
        ]
        for name, value in data["endpoints"].items():
            budget = (
                f"{value['absolute_budget']:g} + {value['relative_budget']:g}"
                + ("" if value.get("gated", True) else " (not gated)")
                if "outside" in value
                else "-"
            )

            def fmt(x):
                return "-" if x is None else f"{x:.3g}"

            lines.append(
                f"| {name} | {value['compared']} | {value.get('outside', '-')} | {budget} "
                f"| {fmt(value['max_absolute_error'])} | {fmt(value['max_relative_error'])} |"
            )
        rej = data["rejections"]
        gates = ", ".join(f"{k} {'pass' if v else 'FAIL'}" for k, v in data["gates"].items())
        lines += [
            "",
            f"Gates: {gates}.",
            f"Python statuses: {data['python_status_counts']}.",
            f"R counts: {data['r_counts']}.",
            f"Status mismatches {data['status_mismatches']}, missingness mismatches "
            f"{data['missingness_mismatches']}.",
            f"BH at {rej['alpha']}: Python {rej['python_discoveries']}, R "
            f"{rej['r_discoveries']}, shared {rej['shared_discoveries']}, Python only "
            f"{len(rej['python_only'])}, R only {len(rej['r_only'])}.",
        ]
        for name, value in data["endpoints"].items():
            for row in value.get("worst", []) if value.get("gated", True) else []:
                extra = (
                    f", statistic Python {row['python_stat']:.6g}, R {row['r_stat']:.6g}"
                    if "python_stat" in row
                    else ""
                )
                lines.append(
                    f"- {name} outside budget: {row['feature_id']} "
                    f"(Python {row['python']:.10g}, R {row['r']:.10g}{extra})"
                )
        for side in ("python_only", "r_only"):
            for row in rej[side]:
                lines.append(
                    f"- {side.replace('_', ' ')}: {row['feature_id']} "
                    f"(Python {row['python_padj']:.6g}, R {row['r_padj']:.6g})"
                )
        if "outlier_flags" in data:
            lines.append(f"Outlier flags: {data['outlier_flags']}.")
            paths = {k: v for k, v in data["search_paths"].items() if not k.endswith("_bins")}
            lines.append(f"Search paths: {paths}.")
        if data.get("conditional_on_failed_dispersion_gate"):
            lines.append(
                "The dispersion gate failed. LRT, p-value, BH and rejection results "
                "above are conditional on that failed gate."
            )
    lines += ["", f"Exit status: {report['exit_status']}.", ""]
    return "\n".join(lines)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("input", type=Path, help="check_pasilla.py output directory")
    parser.add_argument("r_output", type=Path, help="reference/pasilla/generate.R output")
    parser.add_argument("output", type=Path, help="new directory for the reports")
    args = parser.parse_args(argv)
    args.output.mkdir(parents=True, exist_ok=False)
    counts, genes, condition = load_input(args.input)
    metadata = json.loads((args.r_output / "metadata.json").read_text())
    for name, digest in metadata["input_md5"].items():
        actual = hashlib.md5((args.input / name).read_bytes()).hexdigest()
        if actual != digest:
            raise ValueError(f"R used a different {name}")
    r_sizes = pd.read_csv(args.r_output / "size_factors.csv", index_col="sample_id").size_factor
    fixed, estimated, searches = run_python(counts, genes, condition)
    arms = {}
    for arm, result in (("fixed", fixed), ("estimated", estimated)):
        ref = pd.read_csv(args.r_output / f"{arm}.csv", keep_default_na=False, na_values="NA")
        arms[arm] = compare_arm(arm, result, ref, r_sizes, searches)
        result.table.to_csv(args.output / f"python-{arm}.csv", float_format="%.17g")
    report = {
        "protocol": "docs/pasilla-protocol.md",
        "protocol_sha256": sha256(ROOT / "docs/pasilla-protocol.md"),
        "commands": [
            "python reference/check_pasilla.py pasilla_1.40.0.tar.gz INPUT",
            "Rscript --vanilla reference/pasilla/generate.R INPUT R_OUTPUT",
            "python reference/pasilla/compare.py INPUT R_OUTPUT REPORT",
        ],
        "input": {
            "archive_sha256": "75122d45eb2c415d3e94d1b9bc9e4f6978c4504ef7e70f6bfeccb20547cb3db5",
            "sha256": {n: sha256(args.input / n) for n in ("counts.csv", "samples.csv")},
            "bins": len(counts),
            "genes": int(genes.nunique()),
            "samples": counts.columns.tolist(),
            "condition": condition.tolist(),
        },
        "r": {k: v for k, v in metadata.items() if k not in {"input_md5"}},
        "r_output_sha256": {
            p.name: sha256(p) for p in sorted(args.r_output.iterdir()) if p.is_file()
        },
        "scripts_sha256": {
            p: sha256(ROOT / p)
            for p in (
                "reference/check_pasilla.py",
                "reference/pasilla/generate.R",
                "reference/pasilla/compare.py",
                "src/exonara/model.py",
            )
        },
        "python": {
            "exonara": exonara.__version__,
            "python": platform.python_version(),
            "numpy": np.__version__,
            "scipy": scipy.__version__,
            "pandas": pd.__version__,
            "machine": platform.machine(),
        },
        "settings": {
            "fixed_dispersion": FIXED_DISPERSION,
            "prior_variance": PRIOR_VARIANCE,
            "alpha": ALPHA,
            "independent_filtering": False,
            "cooks_filtering": False,
            "budgets": BUDGETS,
        },
        "arms": arms,
    }
    report["exit_status"] = int(not all(arm["passed"] for arm in arms.values()))
    report = jsonable(report)
    (args.output / "report.json").write_text(json.dumps(report, indent=2) + "\n")
    (args.output / "report.md").write_text(markdown(report))
    for arm, data in arms.items():
        print(arm, "PASS" if data["passed"] else "FAIL", data["gates"])
    return report["exit_status"]


if __name__ == "__main__":
    sys.exit(main())
