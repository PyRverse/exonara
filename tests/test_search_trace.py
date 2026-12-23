"""Raw dispersion search decisions against recorded DESeq2 searches (#17)."""

import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import scalar_model as model

ROOT = Path(__file__).parents[1]
spec = importlib.util.spec_from_file_location("search_replay", ROOT / "reference/search/replay.py")
replay = importlib.util.module_from_spec(spec)
spec.loader.exec_module(replay)


@pytest.fixture(scope="module", params=[3, 4])
def traced(request):
    path = ROOT / f"reference/simulation/boundary-df{request.param}.csv"
    inputs = replay.load(path, ROOT / "reference/search/boundary")
    return request.param, inputs, *replay.run(*inputs)


def test_trace_reproduces_the_archived_reference(traced):
    df, (*_, reference, searches), _, _ = traced
    archived = pd.read_csv(ROOT / f"reference/simulation/boundary-df{df}.csv")
    for column in ("raw", "trend", "final", "bh", "raw_iterations", "outlier"):
        np.testing.assert_array_equal(reference[column], archived[column])
    last = replay.last_raw(searches).loc[reference.index]
    grid = [replay.grid_used(i, np.exp(e)) for i, e in zip(last.iterations, last.end, strict=True)]
    # Without a grid the estimate is the end of the last search. With one it moves.
    ends = np.clip(np.exp(last.end), model.MIN_DISPERSION, None)
    unchanged = np.isclose(reference.raw, ends, rtol=1e-12, atol=0)
    np.testing.assert_array_equal(unchanged, ~np.array(grid))


def test_grid_disagreements_explain_every_failed_bin(traced):
    """Holds whichever branch rounding selects for e19 on this platform."""
    df, _, bins, report = traced
    assert report["diagnostic_r_raw_all"]["failed_bins"] == 0
    assert report["diagnostic_r_raw_where_grid_differs"]["failed_bins"] == 0
    if (bins.py_grid == bins.r_grid).all():
        assert report["ordinary"]["failed_bins"] == 0
    if df == 4:
        assert report["ordinary"]["failed_bins"] == 0
    for run in report.values():
        assert run["bh_changes"] == run["outlier_changes"] == run["invalid_python"] == 0


def test_curvature_predicts_deseq2_grid_use(traced):
    _, _, bins, _ = traced
    near = bins[
        (bins.r_start > np.log(1e-7)) & (bins.py_first_score.abs() < replay.CONVERGED_SCORE)
    ]
    margin = near.py_first_score**2 * (1 - 1e-4 - near.py_curvature / 2).abs()
    clear = near[margin > 1e-9]
    assert len(clear) > 15
    rule = clear.py_curvature < replay.CRITICAL_CURVATURE
    np.testing.assert_array_equal(rule, clear.r_grid)
    np.testing.assert_array_equal(rule, clear.py_grid)


def test_e19_restarted_from_a_converged_estimate():
    searches = pd.read_csv(ROOT / "reference/search/boundary/boundary-df3-searches.csv")
    first, second = searches[(searches.id == "g07:e19") & (searches.stage == "raw")].to_dict(
        "records"
    )
    assert second["start"] == first["end"] and first["iterations"] == 8
    assert abs(second["first_score"]) < 1e-5
    # A step without measurable gain was accepted, which selects the grid.
    assert (second["iterations"], second["accepted"], second["last_change"]) == (1, 1, 0)
    reference = pd.read_csv(ROOT / "reference/search/boundary/boundary-df3-bins.csv", index_col=0)
    shift = np.log(reference.raw["g07:e19"]) - second["end"]
    assert 0.02 < abs(shift) < 0.03


def test_observer_rejects_a_different_runtime_search(monkeypatch):
    path = ROOT / "reference/simulation/boundary-df4.csv"
    counts, genes, condition, reference, searches = replay.load(
        path, ROOT / "reference/search/boundary"
    )
    original = model._dispersion_line_search

    def altered(*args):
        value, iterations = original(*args)
        return value * (1 + 1e-12), iterations

    monkeypatch.setattr(model, "_dispersion_line_search", altered)
    with pytest.raises(ValueError, match="does not reproduce"):
        replay.run(counts, genes, condition, reference, searches)
