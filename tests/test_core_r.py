"""The batched core against committed DEXSeq results for seven designs.

reference/core/compare.py judges every limit of docs/core-protocol.md. These tests keep
the limits that do not depend on how rounding falls in the raw dispersion search.
"""

import importlib.util
import json
from pathlib import Path

import numpy as np
import pytest

CORE = Path(__file__).parents[1] / "reference" / "core"
FIXTURES = CORE / "fixtures"
NAMES = ["two-group", "blocked", "two-by-two", "two-by-three", "three-group", "numeric", "sparse"]

spec = importlib.util.spec_from_file_location("core_compare", CORE / "compare.py")
core = importlib.util.module_from_spec(spec)
spec.loader.exec_module(core)


@pytest.fixture(params=NAMES, scope="module")
def data(request):
    return core.load(FIXTURES, FIXTURES, request.param)


def test_each_step_from_the_inputs_of_r(data):
    inputs, bins, _, meta = data
    checks, _ = core.same_inputs(inputs, bins, meta)
    checks.pop("statistic, fallback optimizer")
    assert not {name: check for name, check in checks.items() if not check["passed"]}


def test_whole_run_makes_the_calls_of_r(data):
    inputs, bins, r_genes, meta = data
    assert core.first(meta["default"]["fit_type"]) == "parametric"
    result = core.quietly(inputs)
    checks = core.whole_run(result, bins, "", meta["default"])
    assert not {name: check for name, check in checks.items() if not check["passed"]}
    assert result.gene_qvalues.index.symmetric_difference(r_genes.index).empty
    np.testing.assert_array_equal(result.gene_qvalues.reindex(r_genes.index) < 0.1, r_genes < 0.1)
    assert (result.gene_qvalues < 0.1).any()


def test_archived_reports_cover_every_data_set():
    synthetic = json.loads((CORE / "report.json").read_text())["data"]
    pasilla = json.loads((CORE / "pasilla-report.json").read_text())["data"]
    assert set(synthetic) == set(NAMES) and set(pasilla) == {"pasilla", "pasilla-library"}
    assert all(data["orderings"] >= 20 for data in synthetic.values())
    assert pasilla["pasilla"]["default"]["calls at 0.1"]["shared"] == 233
    assert pasilla["pasilla"]["default"]["gene calls at 0.1"]["shared"] == 157
