"""DEXSeq-style tests of differential exon usage from prepared count tables.

Algorithmic adaptation of DEXSeq 1.58.0 and DESeq2 1.52.0 (see NOTICE/PROVENANCE).
Python implementation, GPL-3.0-or-later.
"""

import warnings
from dataclasses import dataclass, field

import numpy as np
import pandas as pd
from scipy.stats import chi2

from exonara import _trend
from exonara._adjust import benjamini_hochberg, gene_qvalues, independent_filter
from exonara._design import Design, build_design
from exonara._fit import (
    MIN_DISPERSION,
    MIN_MEAN,
    FloatArray,
    batches,
    likelihood_ratio,
    raw_dispersion,
    shrink_dispersion,
)

FIT_TYPES = ("parametric", "mean")


@dataclass
class DEUResult:
    """Per-exon results, gene-level q-values and the diagnostics needed to read them."""

    table: pd.DataFrame
    size_factors: pd.Series
    diagnostics: dict
    gene_qvalues: pd.Series = field(default_factory=lambda: pd.Series(dtype=float))


def _counts(values: pd.DataFrame) -> FloatArray:
    if not isinstance(values, pd.DataFrame) or values.empty:
        raise ValueError("counts must be a nonempty exon-by-sample DataFrame")
    if not values.index.is_unique or not values.columns.is_unique:
        raise ValueError("exon and sample identifiers must be unique")
    if values.index.hasnans or values.columns.hasnans:
        raise ValueError("exon and sample identifiers cannot be missing")
    data = values.to_numpy(dtype=float)
    if not np.isfinite(data).all() or (data < 0).any() or (data != np.floor(data)).any():
        raise ValueError("counts must contain finite, nonnegative integers")
    if (data > 2**31 - 1).any():
        raise ValueError("counts exceed the supported signed 32-bit integer range")
    return data


def estimate_size_factors(counts: pd.DataFrame) -> pd.Series:
    """DEXSeq/DESeq2 median of log ratios, using exons positive in every sample.

    No additional geometric-mean rescaling is applied, matching upstream's
    default ratio estimator with internally computed geometric means.
    """
    data = _counts(counts)
    positive = np.all(data > 0, axis=1)
    if not positive.any():
        raise ValueError("no exon is positive in every sample; supply explicit size_factors")
    log_counts = np.log(data[positive])
    factors = np.exp(np.median(log_counts - log_counts.mean(axis=1, keepdims=True), axis=0))
    return pd.Series(factors, index=counts.columns, name="size_factor")


def _first_labels(labels: list) -> str:
    """Name the first three labels and count the rest, for error messages."""
    shown = ", ".join(repr(label) for label in labels[:3])
    return shown if len(labels) <= 3 else f"{shown} and {len(labels) - 3} more"


def _match_labels(labels: pd.Index, index: pd.Index, name: str) -> None:
    given, wanted = set(labels), set(index)
    if len(labels) != len(index) or given != wanted:
        message = f"{name} identifiers must exactly match the corresponding count axis"
        missing = [label for label in index if label not in given]
        unexpected = [label for label in labels if label not in wanted]
        if missing:
            message += f"; missing from {name}: {_first_labels(missing)}"
        if unexpected:
            message += f"; not in counts: {_first_labels(unexpected)}"
        raise ValueError(message)


def _aligned(series: pd.Series, index: pd.Index, name: str) -> pd.Series:
    if not isinstance(series, pd.Series) or not series.index.is_unique:
        raise ValueError(f"{name} must be a Series with unique identifiers")
    _match_labels(series.index, index, name)
    result = series.reindex(index)
    if result.isna().any():
        raise ValueError(f"{name} cannot contain missing values")
    return result


def _aligned_table(table: pd.DataFrame, index: pd.Index) -> pd.DataFrame:
    if not isinstance(table, pd.DataFrame) or not table.index.is_unique:
        raise ValueError("covariates must be a DataFrame with one uniquely named row per sample")
    if not table.columns.is_unique:
        raise ValueError("covariates must have unique column names")
    _match_labels(table.index, index, "covariates")
    return table.reindex(index)


def _supplied_dispersions(
    dispersions: pd.Series | float, index: pd.Index, maximum: float
) -> FloatArray:
    if np.isscalar(dispersions):
        values = np.full(len(index), float(dispersions))
    else:
        values = _aligned(dispersions, index, "dispersions").to_numpy(dtype=float)
    if (
        not np.isfinite(values).all()
        or (values < MIN_DISPERSION).any()
        or (values > maximum).any()
    ):
        raise ValueError(f"dispersions must be finite and within [1e-8, {maximum}]")
    return values


def _fit_trend(raw: FloatArray, means: FloatArray, fit_type: str, diagnostics: dict) -> FloatArray:
    """Trend value of every bin. A failed curve becomes the mean trend, with a warning."""
    usable = raw > 100 * MIN_DISPERSION
    if usable.sum() < 2:
        raise ValueError("insufficient dispersion estimates above the minimum; supply dispersions")
    diagnostics["dispersion_fit"] = fit_type
    if fit_type == "parametric":
        try:
            level, slope = _trend.parametric_trend(means[usable], raw[usable])
        except _trend.TrendFailure as failure:
            warnings.warn(
                f"the parametric dispersion trend could not be fitted ({failure}); the mean "
                'trend is used instead, as with fit_type="mean". DEXSeq would use a local '
                "regression here, so results will differ from R",
                RuntimeWarning,
                stacklevel=4,
            )
            diagnostics["dispersion_fit"] = "mean"
        else:
            diagnostics["dispersion_trend"] = {"asymptotic": level, "extra_poisson": slope}
            return level + slope / means
    diagnostics["dispersion_trend"] = level = _trend.mean_trend(raw)
    return np.full(len(raw), level)


def _estimate_dispersions(
    y: FloatArray,
    design: Design,
    log_factors: FloatArray,
    means: FloatArray,
    fit_type: str,
    prior_variance: float | None,
    diagnostics: dict,
) -> dict[str, np.ndarray]:
    """Raw estimates, trend and shrinkage for the bins in the columns of ``y``."""
    raw = np.empty(y.shape[1])
    fitted = np.empty_like(y)
    for part in batches(len(raw)):
        estimate = raw_dispersion(y[:, part], design.full, log_factors)
        raw[part], fitted[:, part] = estimate.dispersion, estimate.mean
    trend = _fit_trend(raw, means, fit_type, diagnostics)
    above = raw >= 100 * MIN_DISPERSION
    residuals = np.log(raw[above]) - np.log(trend[above])
    variance = _trend.residual_variance(residuals)
    if prior_variance is None:
        prior_variance = _trend.prior_variance(residuals, design.residual_df)
    diagnostics.update(prior_variance=prior_variance, variance_log_dispersions=variance)
    final = np.empty_like(raw)
    outlier = np.zeros(len(raw), dtype=bool)
    for part in batches(len(raw)):
        final[part], outlier[part] = shrink_dispersion(
            y[:, part],
            design.full,
            fitted[:, part],
            raw[part],
            trend[part],
            variance,
            prior_variance,
        )
    return {
        "dispersion_raw": raw,
        "dispersion_trend": trend,
        "dispersion": final,
        "dispersion_outlier": outlier,
    }


def _statuses(
    this: FloatArray,
    others: FloatArray,
    groups: np.ndarray,
    converged: np.ndarray,
    lowest: FloatArray,
    statistic: FloatArray,
) -> np.ndarray:
    """The most serious remark about each tested bin. Later rules override earlier ones."""
    status = np.full(this.shape[1], "ok", dtype=object)
    status[lowest < MIN_MEAN] = "low_fitted_mean"
    status[np.any(this + others == 0, axis=0)] = "zero_gene_sample"
    for group in np.unique(groups):
        empty = np.all(this[groups == group] == 0, axis=0)
        empty |= np.all(others[groups == group] == 0, axis=0)
        status[empty] = "zero_group"
    status[~converged] = "fit_not_converged"
    status[~np.isfinite(statistic)] = "nonfinite_likelihood"
    return status


def test_deu(
    counts: pd.DataFrame,
    gene_ids: pd.Series,
    condition: pd.Series,
    *,
    covariates: pd.DataFrame | None = None,
    reference: object | None = None,
    size_factors: pd.Series | None = None,
    dispersions: pd.Series | float | None = None,
    prior_variance: float | None = None,
    fit_type: str = "parametric",
    independent_filtering: bool = True,
    alpha: float = 0.1,
) -> DEUResult:
    """Test for differential exon usage between conditions with DEXSeq's model.

    The model is ``~ sample + exon + covariate:exon + condition:exon``, compared with
    the same model without ``condition:exon``. Every bin is tested unless it, or the
    rest of its gene, has no reads at all. ``status`` marks tested bins that need care.

    Parameters
    ----------
    counts
        Raw integer counts, one row per exon bin and one column per sample.
    gene_ids
        Gene of each bin, labelled like the rows of ``counts``.
    condition
        Group of each sample, at least two samples per group. Numbers must be 0
        (reference) and 1. Text and categories may name two or more groups. The
        reference is the first category, or the first label in sorted order.
    covariates
        Optional sample table of variables whose effect may differ between exons, such
        as batch, donor or age. Numeric columns enter as numbers, centered and divided by
        their standard deviation. All others enter as groups.
    reference
        Reference group, if it is not the first one.
    size_factors, dispersions, prior_variance
        Values to use instead of estimates. Dispersions must lie in the inclusive range
        [1e-8, max(10, 2 * number_of_samples)].
    fit_type
        ``"parametric"`` for a trend that falls with the mean count, as DEXSeq does by
        default, or ``"mean"`` for one common value. If the parametric trend cannot be
        fitted, a RuntimeWarning is given and the mean is used.
    independent_filtering, alpha
        Leave bins with low mean counts out of the adjustment, choosing the threshold
        for about the most calls at ``alpha``. Their ``padj`` is missing.
    """
    if fit_type not in FIT_TYPES:
        raise ValueError(f"fit_type must be one of {FIT_TYPES}")
    if not 0 < alpha < 1:
        raise ValueError("alpha must be between 0 and 1")
    if prior_variance is not None and (not np.isfinite(prior_variance) or prior_variance <= 0):
        raise ValueError("prior_variance must be finite and positive")
    _counts(counts)
    genes = _aligned(gene_ids, counts.index, "gene_ids")
    # R orders samples by name. A fixed order also makes results independent of columns.
    order = sorted(counts.columns, key=str)
    data = counts[order].to_numpy(dtype=float).T
    columns = counts[order].columns
    table = None if covariates is None else _aligned_table(covariates, columns)
    design = build_design(_aligned(condition, columns, "condition"), table, reference)
    factors = (
        estimate_size_factors(counts[order])
        if size_factors is None
        else _aligned(size_factors, columns, "size_factors").astype(float)
    )
    if not np.isfinite(factors).all() or (factors <= 0).any():
        raise ValueError("size_factors must be finite and positive")
    n_samples, n_exons = data.shape
    codes = pd.factorize(genes)[0]
    totals = np.stack([np.bincount(codes, weights=row) for row in data])
    others = totals[:, codes] - data
    means = np.mean(data.T / factors.to_numpy(), axis=1)
    diagnostics = {
        "method": "exon-versus-others NB LRT",
        "reference": design.reference,
        "conditions": design.levels,
        "covariates": [] if table is None else [str(name) for name in table.columns],
        "residual_df": design.residual_df,
        "test_df": design.test_df,
        "dispersion_fit": "supplied",
        "prior_variance": prior_variance,
        "optimizer_bins": 0,
    }

    tested = np.flatnonzero((data.sum(axis=0) > 0) & (others.sum(axis=0) > 0))
    y = np.vstack((data[:, tested], others[:, tested]))
    log_factors = np.log(np.tile(factors.to_numpy(), 2))
    columns_out = {
        "dispersion_raw": np.full(n_exons, np.nan),
        "dispersion_trend": np.full(n_exons, np.nan),
        "dispersion": np.full(n_exons, np.nan),
        "dispersion_outlier": np.zeros(n_exons, dtype=bool),
    }
    if dispersions is not None:
        maximum = max(10, 2 * n_samples)
        columns_out["dispersion"] = _supplied_dispersions(dispersions, counts.index, maximum)
    elif len(tested):
        estimates = _estimate_dispersions(
            y, design, log_factors, means[tested], fit_type, prior_variance, diagnostics
        )
        for name, values in estimates.items():
            columns_out[name][tested] = values

    statistic = np.full(n_exons, np.nan)
    status = np.full(n_exons, "zero_exon_or_others", dtype=object)
    names = ["log2_usage_odds_ratio"]
    if design.test_df > 1:
        names = [f"log2_usage_odds_ratio_{level}" for level in design.levels[1:]]
    effects = np.full((len(names), n_exons), np.nan)
    for part in batches(len(tested)):
        bins = tested[part]
        fit = likelihood_ratio(
            y[:, part], design.full, design.reduced, log_factors, columns_out["dispersion"][bins]
        )
        diagnostics["optimizer_bins"] += int(fit.optimized.sum())
        finite = np.isfinite(fit.statistic)
        statistic[bins] = np.where(finite, fit.statistic, np.nan)
        # The model describes the other bins, so the change of this bin has the other sign.
        effects[:, bins] = np.where(finite, -fit.coefficients[-len(names) :] / np.log(2), np.nan)
        status[bins] = _statuses(
            data[:, bins],
            others[:, bins],
            design.groups,
            fit.converged,
            fit.minimum_mean,
            fit.statistic,
        )
    # Sparse bins can have a statistic slightly below zero. Its p-value is one, as in R.
    # A clearly negative one is marked fit_not_converged.
    pvalues = chi2.sf(statistic, design.test_df)
    adjusted = benjamini_hochberg(pvalues)
    diagnostics["independent_filtering"] = independent_filtering
    if independent_filtering:
        chosen = independent_filter(pvalues, means, alpha)
        adjusted = chosen.adjusted
        diagnostics.update(
            filter_alpha=alpha,
            filter_threshold=chosen.threshold,
            filter_quantile=chosen.quantile,
        )
    has_padj = np.isfinite(adjusted)
    diagnostics["filtered_bins"] = int(np.isfinite(pvalues).sum() - has_padj.sum())
    diagnostics["cooks_filtering"] = False
    result = pd.DataFrame(
        {
            "gene_id": genes,
            "exon_base_mean": means,
            **columns_out,
            **dict(zip(names, effects, strict=True)),
            "stat": statistic,
            "pvalue": pvalues,
            "padj": adjusted,
            "status": status,
        },
        index=counts.index,
    )
    diagnostics["status_counts"] = result.status.value_counts().to_dict()
    return DEUResult(
        result,
        factors.reindex(counts.columns).rename("size_factor"),
        diagnostics,
        gene_qvalues(pvalues, genes, has_padj),
    )


# Prevent pytest from collecting the public API when imported into test modules.
test_deu.__test__ = False
