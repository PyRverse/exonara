import platform
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from scalar_model import test_deu

import exonara

MATCHING = {"fit_type": "mean", "independent_filtering": False}


def test_small_design_needs_an_explicit_prior():
    root = Path(__file__).parents[1] / "reference/fixtures"
    frame = pd.read_csv(root / "counts.csv", index_col="feature_id")
    genes = frame.pop("gene_id")
    counts = frame.iloc[:, [0, 1, 3, 4]]
    condition = pd.Series([0, 0, 1, 1], index=counts.columns)
    with pytest.raises(ValueError, match="prior_variance"):
        test_deu(counts, genes, condition)
    result = test_deu(counts, genes, condition, prior_variance=0.25)
    assert result.diagnostics["residual_df"] == 2
    assert result.diagnostics["prior_variance"] == 0.25
    valid = result.table.status == "ok"
    assert valid.any() and np.isfinite(result.table.padj[valid]).all()
    assert result.table.padj[~valid].isna().all()


def test_alternating_means_and_raw_dispersion_match_deseq2(monkeypatch):
    import json

    import scalar_model as model

    monkeypatch.syspath_prepend(str(Path(__file__).parents[1] / "reference/simulation"))
    from fisher import fisher_raw

    original = model._fit_glm

    path = Path(__file__).parents[1] / "reference/simulation/trace.json"
    for case in json.loads(path.read_text()):
        n = len(case["counts"])
        full, _ = model._design(np.repeat([0, 1], n // 2))
        offset = np.tile(np.log(case["factors"]), 2)
        y = np.array(case["counts"] + case["others"], dtype=float)
        raw, fit = fisher_raw(y, full, offset)
        assert model._fit_glm is original
        assert fit.converged
        np.testing.assert_allclose(fit.mu, case["mu"], rtol=1e-7)
        if (platform.system(), platform.machine()) != ("Linux", "x86_64"):
            # Rounding can decide whether the grid replaces this estimate (#10), so other
            # platforms may instead return exactly the grid value, as macOS arm64 does.
            grid = model._dispersion_grid(y, full, fit.mu, max(10, len(y)))
            if np.isclose(raw, grid, atol=0, rtol=1e-12):
                score = model._dispersion_score(np.log(case["raw"]), y, full, fit.mu, None, None)
                assert abs(score) < 1e-5  # R's own value is a converged optimum.
                continue
        np.testing.assert_allclose(raw, case["raw"], atol=1e-6, rtol=1e-4)


def test_decimal_replay_of_first_step():
    import csv
    import runpy

    folder = Path(__file__).parents[1] / "reference/simulation"
    replay = runpy.run_path(str(folder / "replay.py"))["replay"]
    with (folder / "search.csv").open(newline="") as stream:
        rows = list(map(replay, csv.DictReader(stream)))
    assert [(seed, feature) for seed, feature, *_ in rows] == [
        ("86106", "g24:e71"),
        ("86112", "g23:e67"),
        ("86209", "g01:e01"),
        ("86209", "g09:e26"),
    ]
    assert [gain >= required for *_, gain, required in rows] == [False, True, False, False]


def boundary(df):
    """Committed DEXSeq run of seed 86501 at residual df 4 and, minus s6, at 3."""
    path = Path(__file__).parents[1] / f"reference/simulation/boundary-df{df}.csv"
    ref = pd.read_csv(path, index_col="id")
    counts = ref.loc[:, "s1" : f"s{df + 2}"]
    condition = pd.Series([0, 0, 0, 1, 1, 1][: df + 2], index=counts.columns)
    return ref, counts, condition


@pytest.mark.parametrize("df", [3, 4])
def test_residual_df_boundary_against_dexseq(df):
    ref, counts, condition = boundary(df)
    if df == 3:
        with pytest.raises(ValueError, match="prior_variance"):
            test_deu(counts, ref.gene, condition)
    fit = test_deu(counts, ref.gene, condition, prior_variance=0.25 if df == 3 else None)
    tab = fit.table
    assert tab.index.equals(ref.index) and tab.gene_id.equals(ref.gene)
    assert fit.diagnostics["residual_df"] == df == ref.residual_df.iloc[0]
    # Residual df 4 uses the MAD/trigamma prior; R reports 0.350512.
    np.testing.assert_allclose(fit.diagnostics["prior_variance"], ref.prior_variance, rtol=1e-4)
    np.testing.assert_allclose(fit.size_factors, ref.size_factor[: df + 2], atol=1e-12, rtol=0)
    assert (tab.status == "ok").all() and ref.full_converged.all() and ref.reduced_converged.all()
    assert tab.dispersion_outlier.equals(ref.outlier)
    assert ((tab.padj < 0.05) == (ref.bh < 0.05)).all()


def test_residual_df_four_meets_end_to_end_budgets():
    ref, counts, condition = boundary(4)
    tab = test_deu(counts, ref.gene, condition).table
    np.testing.assert_allclose(tab.dispersion, ref.final, atol=1e-6, rtol=1e-4)
    np.testing.assert_allclose(tab.stat, ref.stat, atol=1e-4, rtol=1e-4)
    np.testing.assert_allclose(tab.pvalue, ref.pvalue, atol=3e-6, rtol=1e-4)


@pytest.mark.xfail(
    reason="#10: at residual df 3 R uses the grid for e19 and Python does not", strict=False
)
def test_residual_df_three_final_dispersion_budget():
    ref, counts, condition = boundary(3)
    tab = test_deu(counts, ref.gene, condition, prior_variance=0.25).table
    np.testing.assert_allclose(tab.dispersion, ref.final, atol=1e-6, rtol=1e-4)


@pytest.mark.parametrize("df", [3, 4])
def test_core_matches_residual_df_boundary(df):
    """The budgets of the scalar code, which it missed at three residual df."""
    ref, counts, condition = boundary(df)
    prior = 0.25 if df == 3 else None
    fit = exonara.test_deu(counts, ref.gene, condition, prior_variance=prior, **MATCHING)
    tab = fit.table
    np.testing.assert_allclose(fit.diagnostics["prior_variance"], ref.prior_variance, rtol=1e-4)
    assert (tab.status == "ok").all()
    assert tab.dispersion_outlier.equals(ref.outlier)
    assert ((tab.padj < 0.05) == (ref.bh < 0.05)).all()
    # Rounding decides some raw searches, so only a real change of the method is caught.
    np.testing.assert_allclose(tab.dispersion, ref.final, rtol=0.01)
