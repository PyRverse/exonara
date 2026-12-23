"""Conditions, covariates and designs that cannot be fitted."""

import numpy as np
import pandas as pd
import pytest

from exonara import _design, test_deu

SAMPLES = [f"s{i}" for i in range(8)]


def series(values):
    return pd.Series(values, SAMPLES)


CONDITION = series(list("aabbaabb"))


@pytest.fixture
def data():
    rng = np.random.default_rng(21)
    names = [f"g{i // 4:02d}:E{i % 4}" for i in range(80)]
    counts = pd.DataFrame(rng.negative_binomial(20, 0.1, (80, 8)), names, SAMPLES)
    return counts, pd.Series([name[:3] for name in names], names)


def table(**columns):
    return pd.DataFrame(columns, SAMPLES)


def test_reference_is_the_first_category_or_label(data):
    text = test_deu(*data, CONDITION, dispersions=0.05)
    assert text.diagnostics["reference"] == "a"
    ordered = CONDITION.astype(pd.CategoricalDtype(["b", "unused", "a"]))
    assert test_deu(*data, ordered, dispersions=0.05).diagnostics["conditions"] == ["b", "a"]
    named = test_deu(*data, CONDITION, reference="b", dispersions=0.05)
    assert named.diagnostics["conditions"] == ["b", "a"]
    numbers = test_deu(*data, (CONDITION == "b").astype(int), dispersions=0.05).table
    pd.testing.assert_frame_equal(numbers, text.table)


def test_more_groups_have_one_effect_each(data):
    result = test_deu(*data, series(list("xxyyzzzx")), dispersions=0.05)
    assert result.diagnostics["test_df"] == 2
    assert {"log2_usage_odds_ratio_y", "log2_usage_odds_ratio_z"} <= set(result.table)
    assert "log2_usage_odds_ratio" not in result.table


def test_blocking_removes_an_effect_of_the_batch(data):
    counts, genes = data
    # Unbalanced batches, so that a batch effect looks like a condition effect.
    batch = series(list("uuuvuvvv"))
    counts.loc["g00:E0", batch == "v"] *= 8
    plain = test_deu(counts, genes, CONDITION, dispersions=0.05).table
    blocked = test_deu(counts, genes, CONDITION, covariates=table(batch=batch), dispersions=0.05)
    assert plain.stat["g00:E0"] > 10 > 3.84 > blocked.table.stat["g00:E0"]
    assert blocked.diagnostics["covariates"] == ["batch"]
    assert blocked.diagnostics["residual_df"] == 5


def test_covariates_are_matched_by_label(data):
    covariates = table(age=np.arange(8.0) ** 2, batch=list("uvuvvuvu"))
    expected = test_deu(*data, CONDITION, covariates=covariates, dispersions=0.05).table
    shuffled = covariates.iloc[[3, 1, 7, 0, 2, 6, 5, 4]]
    result = test_deu(*data, CONDITION, covariates=shuffled, dispersions=0.05).table
    pd.testing.assert_frame_equal(result, expected, check_exact=True)
    with pytest.raises(ValueError, match="missing from covariates: 's7'"):
        test_deu(*data, CONDITION, covariates=covariates.iloc[:7], dispersions=0.05)


@pytest.mark.parametrize(
    ("covariates", "message"),
    [
        (table(day=CONDITION), "condition is confounded with 'day'"),
        (table(site=list("uuvvwwvv")), "condition is confounded with 'site'"),
        (table(age=[1, 2, 3, 4, 5, 6, 7, 8], day=list("uuvvuuvv")), "confounded with 'day'"),
        (table(day=list("uvuvuvuv"), plate=list("xyxyxyxy")), "covariate 'plate' is confound"),
        (table(day=["u"] * 8), "covariate 'day' is the same in every sample"),
        (table(age=[1.0] * 8), "covariate 'age' is the same in every sample"),
        (table(age=[1, 2, 3, np.nan, 5, 6, 7, 8]), "covariate 'age' has missing values"),
        (table(donor=SAMPLES), "condition is confounded with 'donor'"),
        (
            table(a=np.arange(8), b=np.arange(8) ** 2, c=[1, 0, 0, 0, 0, 0, 0, 0],
                  d=[0, 1, 0, 0, 0, 0, 0, 0], e=[0, 0, 1, 0, 0, 0, 0, 0],
                  f=[0, 0, 0, 0, 1, 0, 0, 0]),
            "8 samples leave no replicates",
        ),
    ],
)  # fmt: skip
def test_designs_that_cannot_be_fitted_name_the_variable(data, covariates, message):
    with pytest.raises(ValueError, match=message):
        test_deu(*data, CONDITION, covariates=covariates)


@pytest.mark.parametrize("options", [{}, {"dispersions": 0.05}])
def test_the_zero_and_unit_of_a_numeric_covariate_do_not_matter(data, options):
    counts, genes = data
    age = np.array([3, 1, 4, 2, 2, 5, 1, 3])
    counts.loc["g00:E0"] *= age
    covariates = table(age=age)
    # Sums of eight whole numbers and their means are exact, so nothing may change at all.
    expected = test_deu(counts, genes, CONDITION, covariates=covariates, **options)
    assert expected.table.status.eq("ok").all() and expected.diagnostics["optimizer_bins"] == 0
    for shift in (60, 2018, 20230110):
        moved = test_deu(counts, genes, CONDITION, covariates=covariates + shift, **options)
        pd.testing.assert_frame_equal(moved.table, expected.table)
    if options:
        months = test_deu(counts, genes, CONDITION, covariates=12 * covariates + 0.1, **options)
        pd.testing.assert_frame_equal(months.table, expected.table, rtol=1e-6, atol=1e-6)


def test_a_covariate_that_varies_by_rounding_only_is_constant(data):
    covariates = table(dose=[0.3, 0.1 + 0.2] * 4)
    with pytest.raises(ValueError, match="covariate 'dose' is the same in every sample"):
        test_deu(*data, CONDITION, covariates=covariates)


@pytest.mark.parametrize(
    ("condition", "options", "message"),
    [
        (series([0, 0, 1, 1, 2, 2, 2, 2]), {}, "use text or categories"),
        (series(["a"] * 8), {}, "at least two groups"),
        (series(list("aabbbbbc")), {}, "only one in c"),
        (CONDITION, {"reference": "z"}, "'z' is not a group"),
        (series([0, 0, 1, 1, 0, 0, 1, 1]), {"reference": 1}, "text or categorical"),
    ],
)
def test_invalid_conditions(data, condition, options, message):
    with pytest.raises(ValueError, match=message):
        test_deu(*data, condition, **options)


def test_numeric_covariates_enter_as_scaled_numbers():
    values = np.array([3.0, 5.0, 9.0, 2.0])
    column = _design._covariate("age", pd.Series(values))[:, 0]
    np.testing.assert_allclose(column, (values - values.mean()) / values.std(ddof=1), rtol=1e-12)
    flags = _design._covariate("flag", pd.Series([True, False, True]))
    np.testing.assert_array_equal(flags[:, 0], [1, 0, 1])
