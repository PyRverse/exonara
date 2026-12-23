"""Exon fold changes against DEXSeq and by their own properties."""

import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from scipy.optimize import minimize_scalar
from scipy.stats import nbinom

from exonara import estimate_fold_changes, test_deu
from exonara._usage import exon_usage, fitted_means, stabilize, unstabilize

ROOT = Path(__file__).parents[1] / "reference"
FIXTURES = ROOT / "fold_changes" / "fixtures"
RUNS = [
    "two-group-condition",
    "two-group-condition-0",
    "three-group-condition-control",
    "three-group-condition-high",
    "blocked-condition",
    "blocked-batch",
    "sparse-condition",
    "large-gene-condition",
    "large-gene-condition-every",
]


def missing(*columns):
    return {f"{column}, missing" for column in columns}


# Limits of docs/output-protocol.md that fail, with the reason in docs/acceptance.md.
THREE = ["usage_control", "usage_high", "usage_low"]
FAILED = {
    "two-group-condition": {
        "log2fold_treated_control, shipped in general",
        *missing("usage_control", "usage_treated", "log2fold_treated_control"),
    },
    "blocked-condition": missing("usage_control", "usage_treated", "log2fold_treated_control"),
    "three-group-condition-control": missing(
        *THREE, "log2fold_high_control", "log2fold_low_control"
    ),
    "three-group-condition-high": missing(*THREE, "log2fold_control_high", "log2fold_low_high"),
    "two-group-condition-0": {
        "log2fold_treated_control, shipped in general",
        "usage_control, limit",
        "usage_treated, limit",
        "log2fold_treated_control, limit",
    },
    "sparse-condition": {
        "log2fold_male_female, shipped in general",
        "log2fold_male_female, no reads in one group",
        *missing("usage_female", "usage_male", "log2fold_male_female"),
    },
}

spec = importlib.util.spec_from_file_location(
    "fold_change_compare", ROOT / "fold_changes" / "compare.py"
)
compare = importlib.util.module_from_spec(spec)
spec.loader.exec_module(compare)


@pytest.mark.parametrize("name", RUNS)
def test_same_inputs_as_dexseq(name):
    run = compare.load([ROOT / "core" / "fixtures", FIXTURES], FIXTURES, name)
    checks, _ = compare.same_inputs(*run)
    failed = {check for check, found in checks.items() if found["passed"] is False}
    assert failed == FAILED.get(name, set())
    # Every bin that is missing in one tool only belongs to one of the documented cases.
    assert not any("for another reason" in found for found in checks.values())


def test_fitted_expression_of_the_figure():
    run = compare.load([ROOT / "core" / "fixtures"], FIXTURES, "two-group-condition")
    drawn = pd.read_csv(FIXTURES / "two-group-expression.csv", index_col="bin")
    check = compare.expression(*run, drawn)["fitted expression"]
    assert check["passed"] and check["bins"] > 500


@pytest.fixture
def data():
    counts, genes, samples, *_ = compare.load(
        [ROOT / "core" / "fixtures"], FIXTURES, "blocked-condition"
    )
    kept = genes.isin(sorted(genes.unique())[:30])
    return counts[kept], genes[kept], samples


def test_table_has_the_fold_change_of_the_test(data):
    counts, genes, samples = data
    result = test_deu(counts, genes, samples.condition)
    alone = estimate_fold_changes(result)
    assert list(alone.columns) == ["usage_control", "usage_treated", "log2fold_treated_control"]
    pd.testing.assert_series_equal(
        result.table.log2_fold_change, alone.log2fold_treated_control, check_names=False
    )
    columns = list(result.table.columns)
    assert columns.index("log2_fold_change") < columns.index("log2_usage_odds_ratio")


@pytest.mark.parametrize("kind", [int, float, bool])
def test_numeric_conditions_are_groups(data, kind):
    counts, genes, samples = data
    named = test_deu(counts, genes, samples.condition, dispersions=0.05)
    numbers = (samples.condition == "treated").astype(kind)
    result = test_deu(counts, genes, numbers, dispersions=0.05)
    assert list(estimate_fold_changes(result)) == ["usage_0", "usage_1", "log2fold_1_0"]
    pd.testing.assert_frame_equal(result.table, named.table)


def test_other_reference_only_changes_the_sign(data):
    counts, genes, samples = data
    result = test_deu(counts, genes, samples.condition, dispersions=0.05)
    turned = estimate_fold_changes(result, reference="treated")
    np.testing.assert_array_equal(turned.log2fold_control_treated, -result.table.log2_fold_change)


def test_other_variable_ignores_sample_order(data):
    counts, genes, samples = data
    result = test_deu(counts, genes, samples.condition, dispersions=0.05)
    straight = estimate_fold_changes(result, samples.batch)
    reversed_ = test_deu(counts.iloc[:, ::-1], genes, samples.condition, dispersions=0.05)
    turned = estimate_fold_changes(reversed_, samples.batch.sample(frac=1, random_state=1))
    assert list(straight.columns) == ["usage_a", "usage_b", "log2fold_b_a"]
    pd.testing.assert_frame_equal(straight, turned)


def test_gene_expression_does_not_enter_usage():
    y = np.array([[10, 20, 70], [12, 25, 60], [11, 18, 66], [9, 22, 71]], dtype=float)
    y[2:] *= 8
    codes, groups = np.zeros(3, dtype=int), np.array([0, 0, 1, 1])
    others = y.sum(axis=1, keepdims=True) - y
    usage = exon_usage(y, others, codes, np.ones(4), np.full(3, 0.1), groups, None)
    assert np.abs(usage.log2_fold(0)[1]).max() < 0.4
    changed = usage.log_expression[1] - usage.log_expression[0]
    np.testing.assert_allclose(changed, np.log(8), atol=0.3)


def test_fitted_means_maximize_the_likelihood():
    rng = np.random.default_rng(3)
    y = rng.negative_binomial(2, 0.02, (4, 20)).astype(float)
    y[1:, 0] = 0
    factors = np.array([0.3, 1.0, 1.7, 4.0])
    alpha = np.geomspace(1e-8, 20, 20)
    for column, disp, mean in zip(y.T, alpha, fitted_means(y, factors, alpha), strict=True):

        def loss(log_mean, counts=column, size=1 / disp):
            expected = factors * np.exp(log_mean)
            return -nbinom.logpmf(counts, size, size / (size + expected)).sum()

        best = minimize_scalar(loss, bounds=(-5, 12), method="bounded", options={"xatol": 1e-9})
        assert np.log(mean) == pytest.approx(best.x, abs=1e-4)
    assert fitted_means(np.zeros((3, 2)), np.ones(3), np.ones(2)).tolist() == [0, 0]


def switch(rows, max_rows=None):
    """Fold changes of a gene from group totals: two samples with the same counts each."""
    y = np.repeat(np.array(rows, dtype=float), 2, axis=0)
    others = y.sum(axis=1, keepdims=True) - y
    groups = np.repeat(np.arange(len(rows)), 2)
    shape = np.zeros(y.shape[1], dtype=int), np.ones(len(y)), np.full(y.shape[1], 0.1)
    return exon_usage(y, others, *shape, groups, max_rows).log2_fold(0)


@pytest.mark.parametrize("max_rows", [None, 0])
def test_exons_without_reads_in_one_group(max_rows):
    fold = switch([[50, 60, 0], [50, 0, 60]], max_rows)[1]
    assert fold[1] == -np.inf and fold[2] == np.inf
    # A complete switch between two exons leaves no exon to measure the gene with.
    assert switch([[50, 0], [0, 50]], max_rows)[1].tolist() == [-np.inf, np.inf]


def test_exon_that_only_has_itself_to_compare_with_is_missing():
    # The first exon alone sets the level of its gene, so its fold change would always be 0.
    assert np.isnan(switch([[50, 60, 0], [50, 0, 60]])[1, 0])
    fold = switch([[50, 0], [50, 90]])[1]
    assert np.isnan(fold[0]) and fold[1] == np.inf
    # The same if it has no reads in a third group, but not with a second such exon.
    assert np.isnan(switch([[50, 90, 0], [80, 0, 0], [0, 0, 70]])[1, 0])
    assert np.isfinite(switch([[50, 90], [80, 60], [0, 0]])[1]).all()
    # One read is enough to compare with. The model for large genes uses the sum of the rest.
    assert np.isfinite(switch([[50, 1], [50, 90]])[1]).all()
    assert switch([[50, 0], [50, 90]], 0)[1, 0] == -np.inf


def test_sorted_result_table_gives_the_same_fold_changes(data):
    counts, genes, samples = data
    result = test_deu(counts, genes, samples.condition, dispersions=0.05)
    expected = estimate_fold_changes(result)
    result.table = result.table.sort_values("pvalue")
    pd.testing.assert_frame_equal(
        estimate_fold_changes(result), expected.loc[result.table.index], check_exact=True
    )
    whole = result.table
    result.table = whole[whole.gene_id == genes.iloc[0]]
    with pytest.raises(ValueError, match="it lacks .* keep the whole table"):
        estimate_fold_changes(result)
    result.table = pd.concat([whole, whole.iloc[:1]])
    with pytest.raises(ValueError, match="it has other rows"):
        estimate_fold_changes(result)


def test_gene_without_reads_in_one_group_is_missing_there():
    fold = switch([[50, 60, 40], [0, 0, 0], [100, 30, 80]])
    assert np.isnan(fold[1]).all()
    # The other groups can still be compared with each other.
    assert np.isfinite(fold[2]).all() and fold[2, 1] < 0 < fold[2, 0]
    assert np.isnan(switch([[0, 60], [0, 50]])[1, 0])


def test_stabilized_scale_can_be_inverted():
    values = np.array([0, 0.1, 3, 1e6])
    for trend in (None, 0.2, {"asymptotic": 0.04, "extra_poisson": 0.2}):
        np.testing.assert_allclose(unstabilize(stabilize(values, trend), trend), values, atol=1e-9)
    # DEXSeq's own formula, for one value.
    a, b, x = 0.04, 0.2, 7.0
    upstream = 2 * a * np.sqrt(x) + 2 * np.sqrt(a * (b + 1 + a * x))
    upstream = 2 / np.sqrt(a) * np.log(upstream / (2 * np.sqrt(a * (b + 1))))
    assert stabilize(x, trend) == pytest.approx(upstream, rel=1e-12)


def test_unusable_groups_are_errors(data):
    counts, genes, samples = data
    result = test_deu(counts, genes, samples.condition, dispersions=0.05)
    numbers = pd.Series(range(8), index=counts.columns)
    with pytest.raises(ValueError, match="numeric"):
        estimate_fold_changes(result, numbers)
    with pytest.raises(ValueError, match="'low'"):
        estimate_fold_changes(result, reference="low")
    with pytest.raises(ValueError, match="missing from by: 's1'"):
        estimate_fold_changes(result, samples.batch.drop("s1"))
    with pytest.raises(ValueError, match="two groups"):
        estimate_fold_changes(result, pd.Series("a", index=counts.columns))
    result.counts = None
    with pytest.raises(ValueError, match="does not hold its counts"):
        estimate_fold_changes(result)
