"""Hand-checkable boundary cases against a pinned DEXSeq run."""

from dataclasses import replace
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import scalar_model as model
from scipy.stats import false_discovery_control

import exonara

EXPECTED = Path(__file__).parents[1] / "reference" / "sparse" / "expected.csv"
REF = pd.read_csv(EXPECTED, index_col="feature", keep_default_na=False, na_values="NA")
STATUS = {
    "absent": "zero_exon_or_others",
    "empty": "zero_gene_sample",
    "separate": "condition_boundary",
    "below": "fitted_mean_below_supported_floor",
}


def run(genes=REF.gene):
    x = REF.loc[:, "s1":"s6"]
    condition = pd.Series([0, 0, 0, 1, 1, 1], index=x.columns)
    return model.test_deu(
        x, genes, condition, size_factors=condition * 0 + 1, dispersions=0.2
    ).table


def check_family(table):
    assert table.index.equals(REF.index)
    assert table.gene_id.equals(REF.gene)
    valid = table.status == "ok"
    assert table.loc[~valid, ["stat", "pvalue", "padj"]].isna().all().all()
    np.testing.assert_allclose(
        table.padj[valid], false_discovery_control(table.pvalue[valid]), atol=1e-12, rtol=0
    )
    return valid


def test_floor_and_status_by_feature(monkeypatch):
    fit = model._fit_glm
    minima = []

    def inspect(*args):
        fitted = fit(*args)
        assert fitted.converged and np.isfinite(fitted.log_likelihood)
        minima.append(fitted.mu.min())
        return fitted

    monkeypatch.setattr(model, "_fit_glm", inspect)
    table = run()
    valid = check_family(table)
    assert table.status.tolist() == [STATUS.get(name.rstrip("AB"), "ok") for name in REF.index]
    # Full and reduced models, two bins each for valid, below, above and null.
    assert np.max(minima[4:8]) < 0.5 < np.min(minima[8:12])
    assert valid.sum() == 6
    assert REF.finite.sum() == 12
    np.testing.assert_array_equal(REF.finite, REF.pvalue.notna())
    np.testing.assert_allclose(
        REF.padj[REF.finite], false_discovery_control(REF.pvalue[REF.finite])
    )
    np.testing.assert_allclose(table.stat[valid], REF.stat[valid], atol=1e-6, rtol=1e-5)
    np.testing.assert_allclose(table.pvalue[valid], REF.pvalue[valid], atol=2e-6, rtol=1e-5)
    np.testing.assert_allclose(
        table.padj[valid], false_discovery_control(REF.pvalue[valid]), atol=1e-5, rtol=1e-4
    )
    assert table.index[table.padj < 0.05].tolist() == ["validA", "validB"]


@pytest.mark.parametrize("failure", ["glm_fit_failed", "nonfinite_likelihood"])
def test_invalid_optimizer_result_removes_one_neighbor(monkeypatch, failure):
    fit = model._fit_glm
    first = True

    def inject(*args):
        nonlocal first
        result = fit(*args)
        if first:
            first = False
            if failure == "glm_fit_failed":
                return replace(result, converged=False)
            return replace(result, log_likelihood=np.nan)
        return result

    monkeypatch.setattr(model, "_fit_glm", inject)
    table = run()
    assert check_family(table).sum() == 5
    assert table.loc["validA", "status"] == failure
    assert table.loc["validB", "padj"] < 0.05


def test_bad_results_are_detected():
    table = run()
    table.loc["absent", "pvalue"] = 0.0
    with pytest.raises(AssertionError):
        check_family(table)
    with pytest.raises(AssertionError):
        check_family(run(REF.gene.shift(1, fill_value="null")))


def test_core_tests_every_bin_that_dexseq_tests():
    x = REF.loc[:, "s1":"s6"]
    condition = pd.Series([0, 0, 0, 1, 1, 1], index=x.columns)
    table = exonara.test_deu(
        x,
        REF.gene,
        condition,
        size_factors=condition * 0 + 1,
        dispersions=0.2,
        independent_filtering=False,
    ).table
    status = {"empty": "zero_gene_sample", "separate": "zero_group", "below": "low_fitted_mean"}
    status["absent"] = "zero_exon_or_others"
    assert table.status.tolist() == [status.get(name.rstrip("AB"), "ok") for name in REF.index]
    # The tolerances of the six bins that the scalar code could compare.
    np.testing.assert_allclose(table.stat, REF.stat, atol=1e-6, rtol=1e-5)
    np.testing.assert_allclose(table.pvalue, REF.pvalue, atol=2e-6, rtol=1e-5)
    np.testing.assert_allclose(table.padj, REF.padj, atol=1e-5, rtol=1e-4)
    assert (table.padj < 0.05).sum() == 4
