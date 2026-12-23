"""The batched core: algebra, batches, the fallback optimizer and rules for every bin."""

import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from scipy.optimize import minimize
from scipy.stats import nbinom

from exonara import _adjust, _fit, _trend, model, test_deu

FIXTURES = Path(__file__).parents[1] / "reference" / "core" / "fixtures"


@pytest.fixture
def design():
    numeric = [0.3, -1.2, 0.8, 2.0, -0.4]
    return _fit.BlockDesign(np.column_stack((numeric, [0, 0, 1, 1, 1.0])))


@pytest.mark.parametrize("ridge", [0, 0.1])
def test_elimination_equals_dense_least_squares(design, ridge):
    rng = np.random.default_rng(1)
    weights, response = rng.gamma(1, 1, (10, 4)), rng.normal(size=(10, 4))
    coefficients, predictor = design.solve(weights, response, ridge)
    x = design.matrix
    for i in range(4):
        w = weights[:, i]
        dense = np.linalg.solve(
            x.T @ (w[:, None] * x) + ridge * np.eye(x.shape[1]), x.T @ (w * response[:, i])
        )
        np.testing.assert_allclose(coefficients[:, i], dense, atol=1e-10)
        np.testing.assert_allclose(predictor[:, i], x @ dense, atol=1e-10)


def test_determinant_and_slope_equal_dense_algebra(design):
    weights = np.random.default_rng(2).gamma(1, 1, (10, 4))
    value, slope = design.log_determinant(weights)
    x = design.matrix
    for i in range(4):
        w = weights[:, i, None]
        dense = x.T @ (w * x)
        assert value[i] == pytest.approx(np.linalg.slogdet(dense)[1], abs=1e-10)
        expected = np.trace(np.linalg.solve(dense, x.T @ (w**2 * x)))
        assert slope[i] == pytest.approx(expected, rel=1e-10)


def test_posterior_slope_is_the_derivative_of_its_value(design):
    rng = np.random.default_rng(3)
    mean = rng.uniform(1, 200, (10, 5))
    y = rng.poisson(mean).astype(float)
    at = np.log([0.01, 0.05, 0.2, 1.0, 5.0])
    for prior in (None, (np.full(5, -2.0), 0.7)):
        _, slope = _fit._posterior(at, y, mean, design, prior)
        above, _ = _fit._posterior(at + 1e-5, y, mean, design, prior)
        below, _ = _fit._posterior(at - 1e-5, y, mean, design, prior)
        np.testing.assert_allclose(slope, (above - below) / 2e-5, rtol=1e-4, atol=1e-4)


def simulated(seed=4, bins=150, samples=6):
    rng = np.random.default_rng(seed)
    columns = [f"s{i}" for i in range(samples)]
    names = [f"g{i // 5:02d}:E{i % 5}" for i in range(bins)]
    mean = np.exp(rng.normal(4, 1.5, (bins, 1))) * np.ones(samples)
    mean[::25, samples // 2 :] *= 6
    size = 1 / (0.05 + 1 / mean)
    counts = pd.DataFrame(rng.negative_binomial(size, size / (size + mean)), names, columns)
    genes = pd.Series([name.split(":")[0] for name in names], names)
    condition = pd.Series(np.repeat(["a", "b"], [samples // 2, samples - samples // 2]), columns)
    return counts, genes, condition


def test_results_do_not_depend_on_the_batch_size(monkeypatch):
    # reference/core/compare.py checks that they are identical, on larger data as well.
    inputs = simulated()
    expected = test_deu(*inputs)
    for size in (1, 7, 1000):
        monkeypatch.setattr(_fit, "BATCH_SIZE", size)
        result = test_deu(*inputs)
        pd.testing.assert_frame_equal(result.table, expected.table, rtol=1e-9, atol=1e-12)
        pd.testing.assert_series_equal(result.gene_qvalues, expected.gene_qvalues, rtol=1e-9)


def test_column_order_does_not_matter():
    counts, genes, condition = simulated()
    expected = test_deu(counts, genes, condition)
    order = np.random.default_rng(5).permutation(6)
    result = test_deu(counts.iloc[:, order], genes, condition)
    pd.testing.assert_frame_equal(result.table, expected.table, check_exact=True)
    assert result.size_factors.index.equals(counts.columns[order])


def test_expression_change_alone_is_no_usage_change():
    counts = pd.DataFrame(
        [[10, 20, 30, 40, 60, 80], [20, 40, 60, 80, 120, 160]], ["e1", "e2"], list("abcdef")
    )
    genes = pd.Series("g", counts.index)
    condition = pd.Series([0, 0, 0, 1, 1, 1], counts.columns)
    result = test_deu(counts, genes, condition, dispersions=0.2).table
    np.testing.assert_allclose(result.stat, 0, atol=1e-6)
    # Fitting stops at a relative change of 1e-8 in deviance and has a small ridge penalty.
    np.testing.assert_allclose(result.log2_usage_odds_ratio, 0, atol=1e-4)


def test_swapped_groups_change_only_the_sign():
    counts, genes, condition = simulated()
    first = test_deu(counts, genes, condition, dispersions=0.1).table
    second = test_deu(counts, genes, condition, reference="b", dispersions=0.1).table
    # Fitting stops on the change of the deviance, so the two orders stop at other points.
    np.testing.assert_allclose(first.stat, second.stat, atol=1e-3, rtol=1e-5)
    np.testing.assert_allclose(
        first.log2_usage_odds_ratio, -second.log2_usage_odds_ratio, atol=1e-3
    )
    assert first.log2_usage_odds_ratio.iloc[0] > 1


def test_complete_switch_is_tested_and_marked():
    counts, genes, condition = simulated()
    counts.iloc[0] = [300, 350, 280, 0, 0, 0]
    counts.iloc[10:15, 0] = 0
    result = test_deu(counts, genes, condition)
    switch = result.table.iloc[0]
    assert switch.status == "zero_group" and switch.padj < 0.01
    assert switch.log2_usage_odds_ratio < -4
    assert result.gene_qvalues["g00"] < 0.01
    silent = result.table.iloc[10:15]
    assert (silent.status == "zero_gene_sample").all() and silent.pvalue.notna().all()
    assert result.diagnostics["status_counts"]["zero_group"] >= 1


def test_all_zero_counts_have_no_results():
    counts, genes, condition = simulated()
    counts.iloc[:, :] = 0
    factors = pd.Series(1.0, counts.columns)
    result = test_deu(counts, genes, condition, size_factors=factors)
    assert (result.table.status == "zero_exon_or_others").all()
    assert result.table.pvalue.isna().all() and result.gene_qvalues.empty


def test_nonfinite_statistics_are_never_reported(monkeypatch):
    original = model.likelihood_ratio

    def broken(*args):
        result = original(*args)
        result.statistic[1] = np.nan
        result.statistic[2] = np.inf
        result.converged[3] = False
        return result

    monkeypatch.setattr(model, "likelihood_ratio", broken)
    table = test_deu(*simulated(), dispersions=0.1).table
    assert table.status.iloc[1:4].tolist() == ["nonfinite_likelihood"] * 2 + ["fit_not_converged"]
    assert table[["stat", "pvalue", "padj"]].iloc[1:3].isna().all().all()
    assert np.isfinite(table.pvalue.iloc[3])


def fallback():
    table = pd.read_csv(FIXTURES / "fallback.csv")
    table.index = table.gene + ":" + table.feature
    tested = table[table.stat.notna()]
    others = table.groupby("gene")[[f"s{i}" for i in range(1, 7)]].transform("sum")
    this = table.loc[:, "s1":"s6"]
    y = np.hstack((this, others - this))[table.stat.notna()].T.astype(float)
    full = _fit.BlockDesign(np.array([[0, 0, 0, 1, 1, 1.0]]).T)
    return tested, y, full, _fit.BlockDesign(np.empty((6, 0)))


def test_fallback_optimizer_is_used_where_deseq2_uses_it():
    tested, y, full, reduced = fallback()
    result = _fit.likelihood_ratio(y, full, reduced, np.zeros(12), tested.dispersion.to_numpy())
    usual = ~result.optimized
    assert usual.sum() > 30 and result.optimized.sum() > 30
    np.testing.assert_allclose(result.statistic[usual], tested.stat[usual], atol=1e-5, rtol=1e-5)
    # Which rows fail is a matter of overflow and cycles, hardly of rounding.
    slow = tested.iterations.to_numpy() >= 100
    fit = _fit.fit_glm(y, full, np.zeros(12), tested.dispersion.to_numpy())
    assert np.mean(fit.optimized == slow) > 0.95
    # The optimizer stops at different points in R and SciPy, so only the decision is compared.
    settled = tested.full_converged.astype(bool) & tested.reduced_converged.astype(bool)
    settled = settled.to_numpy() & result.converged & result.optimized
    assert settled.sum() > 20
    called = result.statistic[settled] > 3.84
    np.testing.assert_array_equal(called, tested.stat[settled] > 3.84)


def test_fallback_optimizer_reaches_the_penalized_maximum():
    y = np.array([570, 0, 643, 232, 232, 1111, 984, 4564, 0, 4218, 2009, 1408.0])
    alpha = 0.0019
    design = _fit.BlockDesign(np.array([[0, 0, 0, 1, 1, 1.0]]).T)

    def objective(beta):
        mean = 2.0 ** (design.matrix @ beta)
        fitted = nbinom.logpmf(y, 1 / alpha, 1 / (1 + alpha * mean)).sum()
        return -fitted + 0.5e-6 * beta @ beta

    start = np.linalg.lstsq(design.matrix, np.log2(y + 0.1), rcond=None)[0]
    beta, mean, _ = _fit.optimize_bin(y, design.matrix, np.ones(12), alpha, start)
    np.testing.assert_allclose(mean, np.exp(design.matrix @ beta), rtol=1e-10)
    found = objective(beta / np.log(2))
    best = minimize(objective, start, method="BFGS", options={"maxiter": 5000}).fun
    assert found < objective(start) - 100
    assert found == pytest.approx(best, abs=1e-2)


def test_optimizer_starts_where_deseq2_starts_it(monkeypatch):
    _, y, design, _ = fallback()
    alpha = fallback()[0].dispersion.to_numpy()
    starts = []

    def recorded(y, matrix, factors, alpha, start):
        starts.append((y, start))
        return start * _fit.LOG2, np.ones(12), True

    monkeypatch.setattr(_fit, "optimize_bin", recorded)
    _fit.fit_glm(y, design, np.zeros(12), alpha)
    first = [np.linalg.lstsq(design.matrix, np.log(row + 0.1), rcond=None)[0] for row, _ in starts]
    # DESeq2 1.52.0 passes these natural-log coefficients on as log2 values.
    natural = [np.allclose(a, b, atol=1e-8) for a, (_, b) in zip(first, starts, strict=True)]
    assert sum(natural) > 5


def test_unsettled_fits_are_marked_in_either_model():
    tested, y, full, reduced = fallback()
    alpha = tested.dispersion.to_numpy()
    converged = [_fit.fit_glm(y, d, np.zeros(12), alpha).converged for d in (full, reduced)]
    result = _fit.likelihood_ratio(y, full, reduced, np.zeros(12), alpha)
    assert (~converged[0]).any() and (~converged[1]).any()
    assert not result.converged[~converged[0] | ~converged[1]].any()
    samples = [f"s{i}" for i in range(1, 7)]
    table = pd.read_csv(FIXTURES / "fallback.csv")
    names = table.gene + ":" + table.feature
    public = test_deu(
        table[samples].set_axis(names),
        table.gene.set_axis(names),
        pd.Series(list("aaabbb"), samples),
        size_factors=pd.Series(1.0, samples),
        dispersions=table.dispersion.set_axis(names),
    ).table
    marked = public.status[public.stat.notna()] == "fit_not_converged"
    np.testing.assert_array_equal(marked, ~result.converged)


def test_fits_that_stop_short_are_never_called_converged():
    # A covariate far from zero needs coefficients that the optimizer cannot reach. test_deu
    # scales covariates, so this uses the fitting functions directly.
    rng = np.random.default_rng(5)
    age = np.array([3, 1, 4, 2, 2, 5, 1, 3.0])
    group = np.repeat([0, 1.0], 4)
    mean = np.exp(rng.normal(3, 1.5, 300)) * np.ones((16, 1))
    y = rng.negative_binomial(20, 1 / (1 + 0.05 * mean)).astype(float)

    def fit(age):
        full = _fit.BlockDesign(np.column_stack((age, group)))
        reduced = _fit.BlockDesign(age[:, None])
        with np.errstate(all="ignore"):
            return _fit.likelihood_ratio(y, full, reduced, np.zeros(16), np.full(300, 0.05))

    expected = fit(age - age.mean())
    assert expected.converged.all()
    for shift in (100, 2018):
        result = fit(age + shift)
        wrong = ~(np.abs(result.statistic - expected.statistic) < 0.1)
        assert wrong.sum() > 10 and not result.converged[wrong].any()


@pytest.mark.parametrize(
    ("statistic", "mean", "fitted", "converged"),
    [
        (-0.1, 3.0, (True, True), False),
        (-0.1, 0.1, (True, True), True),
        (-2.0, 0.1, (True, True), False),
        (-1e-4, 3.0, (True, True), True),
        (0.1, 3.0, (True, False), False),
        (0.1, 3.0, (False, True), False),
    ],
)
def test_failed_fits_and_clearly_negative_statistics_are_not_converged(
    monkeypatch, statistic, mean, fitted, converged
):
    # One count of zero: the statistic is twice the difference of the two fitted means.
    alpha = 1e-8
    fits = [
        _fit.GLMFit(np.zeros((1, 1)), np.array([[m]]), np.array([ok]), np.array([False]))
        for m, ok in zip((mean - statistic / 2, mean), fitted, strict=True)
    ]
    monkeypatch.setattr(_fit, "fit_glm", lambda *args: fits.pop(0))
    result = _fit.likelihood_ratio(np.zeros((1, 1)), None, None, None, np.array([alpha]))
    assert result.statistic[0] == pytest.approx(statistic, rel=1e-3)
    assert result.converged[0] == converged


def test_shrinkage_uses_the_grid_and_caps_the_result(design, monkeypatch):
    rng = np.random.default_rng(11)
    mean = rng.uniform(20, 200, (10, 4))
    y = rng.negative_binomial(5, 1 / (1 + 0.2 * mean)).astype(float)
    raw, trend = np.array([0.2, 0.3, 0.1, 12.0]), np.full(4, 0.15)
    inputs = y, design, mean, raw, trend, 0.5, 0.4
    expected, outlier = _fit.shrink_dispersion(*inputs)
    # Twice the five samples, although a raw estimate may be higher if it is supplied.
    assert outlier.tolist() == [False, False, False, True] and expected[3] == 10

    def endless(initial, *args):
        return np.full(len(initial), 2.0), np.full(len(initial), _fit.MAX_ITERATIONS)

    monkeypatch.setattr(_fit, "search_dispersion", endless)
    found, _ = _fit.shrink_dispersion(*inputs)
    # The points of the finer grid are 12% apart.
    np.testing.assert_allclose(found, expected, rtol=0.07)


def test_failed_parametric_trend_warns_and_uses_the_mean():
    counts, genes, condition = simulated()
    rng = np.random.default_rng(6)
    # Variation that grows with the mean contradicts a curve that falls with it.
    mean = np.exp(np.linspace(2, 9, len(counts)))[:, None] * np.ones(6)
    size = 1 / (0.0005 * mean**0.8)
    counts[:] = rng.negative_binomial(size, size / (size + mean))
    with pytest.warns(RuntimeWarning, match="parametric dispersion trend .* mean trend is used"):
        result = test_deu(counts, genes, condition)
    assert result.diagnostics["dispersion_fit"] == "mean"
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        expected = test_deu(counts, genes, condition, fit_type="mean")
    pd.testing.assert_frame_equal(result.table, expected.table)


def test_parametric_trend_is_the_gamma_likelihood_optimum():
    means = np.geomspace(1, 1e4, 300)
    noise = np.random.default_rng(7).gamma(4, 1 / 4, 300)
    dispersions = (0.05 + 2 / means) * noise

    def objective(log_coefficients):
        level, slope = np.exp(log_coefficients)
        fitted = level + slope / means
        return np.sum(dispersions / fitted + np.log(fitted))

    best = np.exp(minimize(objective, np.log([0.05, 2]), tol=1e-10).x)
    np.testing.assert_allclose(_trend.parametric_trend(means, dispersions), best, rtol=1e-5)
    with pytest.raises(_trend.TrendFailure):
        _trend.parametric_trend(np.full(20, 10.0), noise[:20])


def test_parametric_trend_repeats_until_the_same_bins_are_used(monkeypatch):
    means = np.geomspace(1, 1e4, 300)
    dispersions = (0.01 + 0.5 / means) * np.exp(np.random.default_rng(22).normal(0, 2.2, 300))
    original = _trend._gamma_regression
    used = []

    def recorded(x, y, start):
        used.append(len(x))
        return original(x, y, start)

    monkeypatch.setattr(_trend, "_gamma_regression", recorded)
    level, slope = _trend.parametric_trend(means, dispersions)
    ratio = dispersions / (level + slope / means)
    assert len(used) > 3 and used[-1] == np.sum((ratio > 1e-4) & (ratio < 15))


@pytest.mark.parametrize("residual_df", [1, 2, 3])
@pytest.mark.parametrize("variance", [1.0, 3.0])
def test_small_design_prior_recovers_a_simulated_variance(residual_df, variance):
    rng = np.random.default_rng(8)
    residuals = np.log(rng.chisquare(residual_df, 20000) / residual_df)
    residuals += rng.normal(0, np.sqrt(variance), 20000)
    assert _trend.prior_variance(residuals, residual_df) == pytest.approx(variance, abs=0.25)


def test_smoother_keeps_straight_lines():
    smoother = _trend._smoother()
    np.testing.assert_allclose(smoother.sum(axis=1), 1, atol=1e-10)
    np.testing.assert_allclose(smoother @ _trend.VARIANCES, _trend.FINE_VARIANCES, atol=1e-9)


def test_filter_drops_low_means_only_when_it_gains_calls():
    rng = np.random.default_rng(9)
    means = np.r_[rng.uniform(0.1, 5, 900), rng.uniform(50, 500, 100)]
    pvalues = np.r_[rng.uniform(0.2, 1, 900), rng.uniform(0, 0.02, 100)]
    chosen = _adjust.independent_filter(pvalues, means, 0.1)
    assert chosen.threshold > 1
    kept = means >= chosen.threshold
    np.testing.assert_allclose(
        chosen.adjusted[kept], _adjust.benjamini_hochberg(pvalues[kept]), rtol=1e-12
    )
    assert np.isnan(chosen.adjusted[~kept]).all()
    few = _adjust.independent_filter(np.r_[1e-9, rng.uniform(0.2, 1, 999)], means, 0.1)
    assert np.isfinite(few.adjusted).all()


def test_gene_qvalue_by_hand():
    pvalues = np.array([0.01, 0.5, 0.04, 0.2, 0.9, np.nan])
    genes = pd.Series(["b", "b", "a", "c", "c", "d"])
    result = _adjust.gene_qvalues(pvalues, genes, np.isfinite(pvalues))
    # Two genes with two bins and one with a single bin.
    expected = {
        "b": 2 * (1 - 0.99**2) + 0.01,
        "a": (2 * (1 - 0.96**2) + 0.04) / 2,
        "c": (2 * (1 - 0.8**2) + 0.2) / 3,
    }
    assert result.index.tolist() == ["b", "a", "c"]
    np.testing.assert_allclose(result, list(expected.values()), rtol=1e-12)


@pytest.mark.parametrize(
    "options", [{"fit_type": "local"}, {"alpha": 0}, {"alpha": 1.5}, {"prior_variance": 0}]
)
def test_invalid_options_are_rejected(options):
    with pytest.raises(ValueError, match=next(iter(options))):
        test_deu(*simulated(), **options)
