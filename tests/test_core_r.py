"""The batched core against committed DEXSeq results for eight designs.

reference/core/compare.py judges every limit of docs/core-protocol.md. A few raw
dispersions depend on how rounding falls, which may differ between machines. Calls from
counts alone are therefore tested only where such a difference cannot change them. For the
sets in FRAGILE it can (docs/acceptance.md). Their tests start from R's raw dispersions.
"""

import importlib.util
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

CORE = Path(__file__).parents[1] / "reference" / "core"
FIXTURES = CORE / "fixtures"
NAMES = [
    "two-group", "blocked", "two-by-two", "two-by-three",
    "three-group", "numeric", "narrow-age", "sparse",
]  # fmt: skip
FRAGILE = {"two-by-two", "two-by-three", "three-group"}

spec = importlib.util.spec_from_file_location("core_compare", CORE / "compare.py")
core = importlib.util.module_from_spec(spec)
spec.loader.exec_module(core)


@pytest.fixture(params=NAMES, scope="module")
def data(request):
    return request.param, *core.load(FIXTURES, FIXTURES, request.param)


def test_each_step_from_the_inputs_of_r(data):
    _, inputs, bins, _, meta = data
    checks, fallback = core.same_inputs(inputs, bins, meta)
    # These sets have no such bins. test_core.py tests the optimizer on data that need it.
    assert fallback == 0 and checks.pop("statistic, fallback optimizer")["passed"] is None
    assert {"calls at 0.1, R's raw dispersions", "calls at 0.05, alpha 0.05"} <= set(checks)
    assert not {name: check for name, check in checks.items() if not check["passed"]}


def test_whole_run_makes_the_calls_of_r(data):
    name, inputs, bins, r_genes, meta = data
    assert core.first(meta["default"]["fit_type"]) == "parametric"
    if name in FRAGILE:
        with core.raw_from(bins.raw[bins.tested].to_numpy()):
            result = core.quietly(inputs)
    else:
        moved = pd.read_csv(FIXTURES / f"{name}-reordered.csv")
        assert not moved[["calls_differ", "missing_differs"]].any(axis=None)
        result = core.quietly(inputs)
    checks = core.whole_run(result, bins, "", meta["default"])
    assert not {name: check for name, check in checks.items() if not check["passed"]}
    assert result.gene_qvalues.index.symmetric_difference(r_genes.index).empty
    np.testing.assert_array_equal(result.gene_qvalues.reindex(r_genes.index) < 0.1, r_genes < 0.1)
    assert (result.gene_qvalues < 0.1).any()


def test_archived_reports_cover_every_data_set():
    report = json.loads((CORE / "report.json").read_text())
    synthetic = report["data"]
    pasilla = json.loads((CORE / "pasilla-report.json").read_text())["data"]
    assert set(synthetic) == set(NAMES) and set(pasilla) == {"pasilla", "pasilla-library"}
    assert all(data["orderings"] >= 20 for data in synthetic.values())
    settled = report["fallback_test_data"]["settled"]
    assert settled["passed"] and not report["fallback_test_data"]["all"]["passed"]
    assert pasilla["pasilla"]["default"]["calls at 0.1"]["shared"] == 233
    assert pasilla["pasilla"]["default"]["gene calls at 0.1"]["shared"] == 157
