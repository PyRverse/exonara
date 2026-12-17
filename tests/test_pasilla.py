"""Alignment and gating checks for the Pasilla comparison, without the real data."""

import json
import runpy
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from exonara import test_deu

ROOT = Path(__file__).parents[1]
compare = runpy.run_path(str(ROOT / "reference/pasilla/compare.py"))


def small():
    frame = pd.read_csv(ROOT / "reference/fixtures/counts.csv", index_col="feature_id")
    genes = frame.pop("gene_id")
    keep = genes.isin(genes.value_counts()[lambda x: x > 1].index) & (frame > 0).all(axis=1)
    counts = frame.loc[keep, frame.columns[[0, 1, 3, 4]]]
    counts.index = genes[keep] + ":" + counts.index
    condition = pd.Series([0, 0, 1, 1], index=counts.columns)
    result = test_deu(counts, genes[keep].set_axis(counts.index), condition, dispersions=0.2)
    table = result.table
    reference = pd.DataFrame(
        {
            "feature_id": table.index,
            "gene_id": table.gene_id.to_numpy(),
            "dispersion": table.dispersion.to_numpy(),
            "stat": table.stat.to_numpy(),
            "pvalue": table.pvalue.to_numpy(),
            "padj": table.padj.to_numpy(),
            "full_converged": True,
            "reduced_converged": True,
            "min_fitted_mean": 10.0,
            "exon_or_others_zero": False,
            "all_zero": False,
        }
    )
    return result, reference


def test_identical_reference_passes_fixed_arm():
    result, reference = small()
    report = compare["compare_arm"]("fixed", result, reference, result.size_factors)
    assert report["passed"], report["gates"]
    assert report["rejections"]["identical_sets"]


@pytest.mark.parametrize(
    "corrupt",
    [
        lambda r: r.iloc[[1, 0, *range(2, len(r))]].reset_index(drop=True),
        lambda r: r.iloc[1:].reset_index(drop=True),
        lambda r: r.assign(feature_id=np.roll(r.feature_id, 1)),
        lambda r: r.assign(gene_id=np.roll(r.gene_id, 1)),
        lambda r: r.assign(feature_id=r.feature_id.where(r.index != 1, r.feature_id[0])),
    ],
    ids=["swapped", "dropped", "shifted-ids", "shifted-genes", "duplicated"],
)
def test_misaligned_bins_are_rejected(corrupt):
    result, reference = small()
    mismatched = corrupt(reference)
    with pytest.raises(ValueError, match="Bin IDs|Gene mapping|Duplicate"):
        compare["compare_arm"]("fixed", result, mismatched, result.size_factors)


def test_relabelled_values_fail_the_gates():
    result, reference = small()
    # Same IDs, but statistics belong to the neighbouring bin.
    moved = reference.copy()
    for column in ("stat", "pvalue", "padj"):
        moved[column] = np.roll(moved[column], 1)
    report = compare["compare_arm"]("fixed", result, moved, result.size_factors)
    assert not report["passed"]
    assert not report["gates"]["stat"] and not report["gates"]["pvalue"]


def test_bh_matches_step_up_definition():
    p = np.array([0.01, np.nan, 0.04, 0.03, 0.2])
    np.testing.assert_allclose(
        compare["bh"](p), [0.04, np.nan, 0.16 / 3, 0.16 / 3, 0.2], equal_nan=True, atol=1e-15
    )


def test_archived_report_records_both_arms_separately():
    report = json.loads((ROOT / "reference/pasilla/report.json").read_text())
    assert set(report["arms"]) == {"fixed", "estimated"}
    assert report["input"]["bins"] == 25353 and report["input"]["genes"] == 5222
    estimated = report["arms"]["estimated"]
    assert estimated["passed"] == all(estimated["gates"].values())
    assert estimated["conditional_on_failed_dispersion_gate"] == (
        not estimated["gates"]["dispersion"]
    )
    assert report["exit_status"] == int(not all(a["passed"] for a in report["arms"].values()))
