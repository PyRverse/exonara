"""Dispersion trend and the prior variance around it.

Adapted from DESeq2 1.52.0 (LGPL >= 3): parametricDispersionFit,
estimateDispersionsFit and estimateDispersionsPriorVar in R/core.R. The gamma
regression follows the stopping rules of R's glm.fit, and the smoother those of R's
loess. See NOTICE and PROVENANCE.md.
"""

from functools import cache
from importlib.resources import files

import numpy as np
from scipy.special import polygamma
from scipy.stats import trim_mean

from exonara._fit import MIN_DISPERSION, FloatArray


class TrendFailure(ValueError):
    """The parametric curve does not describe the raw dispersions."""


def _gamma_regression(x: FloatArray, y: FloatArray, start: FloatArray) -> tuple[FloatArray, bool]:
    """Gamma regression with identity link on 1 and x, with R's glm.fit rules."""
    design = np.column_stack((np.ones_like(x), x))

    def deviance(mean: FloatArray) -> float:
        if not (np.isfinite(mean).all() and (mean > 0).all()):
            return np.inf
        return float(-2 * np.sum(np.log(y / mean) - (y - mean) / mean))

    accepted = start
    mean = design @ start
    previous = deviance(mean)
    if not np.isfinite(previous):
        raise TrendFailure("no valid starting values")
    for _ in range(25):
        # Working weights are 1 / mean^2 and the working response is y itself.
        beta, _, rank, _ = np.linalg.lstsq(design / mean[:, None], y / mean, rcond=1e-11)
        if rank < 2:
            raise TrendFailure("the means do not vary")
        mean = design @ beta
        current = deviance(mean)
        for _ in range(25):
            if np.isfinite(current):
                break
            beta = (beta + accepted) / 2
            mean = design @ beta
            current = deviance(mean)
        else:
            raise TrendFailure("the step size cannot be corrected")
        if abs(current - previous) / (abs(current) + 0.1) < 1e-8:
            return beta, True
        previous, accepted = current, beta
    return beta, False


def parametric_trend(means: FloatArray, dispersions: FloatArray) -> tuple[float, float]:
    """Fit dispersion = a + b / mean and return a and b, or raise TrendFailure."""
    coefficients = np.array([0.1, 1.0])
    for _ in range(11):
        ratio = dispersions / (coefficients[0] + coefficients[1] / means)
        good = (ratio > 1e-4) & (ratio < 15)
        if not good.any():
            raise TrendFailure("no dispersion lies near the curve")
        old = coefficients
        coefficients, converged = _gamma_regression(1 / means[good], dispersions[good], old)
        if not (coefficients > 0).all():
            raise TrendFailure("a coefficient is not positive")
        if converged and np.sum(np.log(coefficients / old) ** 2) < 1e-6:
            return float(coefficients[0]), float(coefficients[1])
    raise TrendFailure("the fit did not converge")


def mean_trend(dispersions: FloatArray) -> float:
    """DESeq2's fitType="mean": a trimmed mean without the smallest estimates."""
    return float(trim_mean(dispersions[dispersions > 10 * MIN_DISPERSION], 0.001))


def residual_variance(residuals: FloatArray) -> float:
    """Squared and scaled median absolute deviation of log dispersion residuals."""
    return float((1.4826 * np.median(np.abs(residuals - np.median(residuals)))) ** 2)


BREAKS = np.arange(-20, 21) / 2
VARIANCES = np.linspace(0, 8, 200)
FINE_VARIANCES = np.linspace(0, 8, 1000)


@cache
def _simulated_histograms(residual_df: int) -> FloatArray:
    """DESeq2's simulated residuals: 200 prior variances by 40 histogram bins, as counts."""
    text = files("exonara").joinpath("small_design_prior.csv").read_text(encoding="utf-8")
    table = np.loadtxt(text.splitlines(), delimiter=",", skiprows=1)
    table = table[table[:, 0] == residual_df]
    return table[:, 2:]


def _local_quadratic(x: FloatArray, at: float, neighbours: int) -> tuple[FloatArray, FloatArray]:
    """Weights that give the value and slope of a local quadratic fit at one point."""
    distance = np.abs(x - at)
    width = np.sort(distance)[neighbours - 1]
    scaled = distance / width
    weight = np.where(scaled < 1, (1 - scaled**3) ** 3, 0.0)
    basis = np.column_stack((np.ones_like(x), x - at, (x - at) ** 2))
    root = np.sqrt(weight)[:, None]
    inverse = np.linalg.pinv(basis * root) * root.T
    return inverse[0], inverse[1]


@cache
def _smoother() -> FloatArray:
    """loess(y ~ VARIANCES, span = 0.2) predicted at FINE_VARIANCES, as a matrix.

    R fits the local quadratics only at the corners of a tree of intervals and joins
    them with cubics. An interval is cut at its median point until it holds at most
    n * span * 0.2 points.
    """
    x = VARIANCES
    neighbours, largest = 40, 8
    margin = 0.005 * (x[-1] - x[0])
    corners = [x[0] - margin, x[-1] + margin]
    pending = [(0, len(x))]
    while pending:
        low, high = pending.pop()
        if high - low > largest:
            middle = (low + high + 1) // 2
            corners.append(x[middle - 1])
            pending += [(low, middle), (middle, high)]
    corners = np.sort(corners)
    fits = [_local_quadratic(x, at, neighbours) for at in corners]
    values = np.stack([value for value, _ in fits])
    slopes = np.stack([slope for _, slope in fits])
    cell = np.clip(np.searchsorted(corners, FINE_VARIANCES) - 1, 0, len(corners) - 2)
    width = (corners[cell + 1] - corners[cell])[:, None]
    t = (FINE_VARIANCES - corners[cell])[:, None] / width
    return (
        (1 - t) ** 2 * (1 + 2 * t) * values[cell]
        + t**2 * (3 - 2 * t) * values[cell + 1]
        + t * (1 - t) ** 2 * width * slopes[cell]
        - t**2 * (1 - t) * width * slopes[cell + 1]
    )


def _simulated_prior(residuals: FloatArray, residual_df: int) -> float:
    """Match the residual histogram to simulated ones, for 1 to 3 residual df."""
    kept = residuals[(residuals > BREAKS[0]) & (residuals < BREAKS[-1])]
    # R's hist closes intervals on the right and moves the breaks up very slightly.
    cells = np.searchsorted(BREAKS + 5e-8, kept, side="left") - 1
    observed = np.bincount(cells, minlength=len(BREAKS) - 1) / len(kept) * 2
    counts = _simulated_histograms(residual_df)
    simulated = counts / counts.sum(axis=1, keepdims=True) * 2
    divergence = np.empty(len(simulated))
    for i, density in enumerate(simulated):
        both = np.concatenate((observed, density))
        small = both[both > 0].min()
        divergence[i] = np.sum(observed * (np.log(observed + small) - np.log(density + small)))
    return float(FINE_VARIANCES[np.argmin(_smoother() @ divergence)])


def prior_variance(residuals: FloatArray, residual_df: int) -> float:
    """Variance of the log dispersion prior, at least 0.25."""
    if residual_df <= 3:
        estimate = _simulated_prior(residuals, residual_df)
    else:
        estimate = residual_variance(residuals) - float(polygamma(1, residual_df / 2))
    return max(estimate, 0.25)
