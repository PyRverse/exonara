"""Batched negative-binomial fits that follow DESeq2's rules for every bin.

Adapted from DESeq2 1.52.0 (LGPL >= 3): fitBeta, fitDisp and fitDispGrid in
src/DESeq2.cpp, and fitNbinomGLMs, estimateDispersionsGeneEst and
estimateDispersionsMAP in R. See NOTICE and PROVENANCE.md.

Arrays hold one column per bin and one row per observation: first this bin in
every sample, then the other bins of its gene in every sample. Sums over samples
are written as loops of whole-row operations. A matrix product or an array sum may
round differently for another number of columns, and results must not depend on
how bins are grouped into batches.
"""

from collections.abc import Iterable, Iterator
from dataclasses import dataclass

import numpy as np
from numpy.typing import NDArray
from scipy.optimize import minimize
from scipy.special import digamma, gammaln

FloatArray = NDArray[np.float64]
BoolArray = NDArray[np.bool_]

BATCH_SIZE = 4096
MIN_DISPERSION = 1e-8
MIN_MEAN = 0.5
LOG2 = np.log(2.0)
# DESeq2's prior precision of 1e-6 for log2 coefficients, on the natural log scale.
RIDGE_LOG2 = 1e-6
RIDGE = RIDGE_LOG2 / LOG2**2
MAX_COEFFICIENT = 30.0
MAX_ITERATIONS = 100
# The full model contains the reduced one, so its statistic cannot be clearly negative.
# Holding low means at 0.5 while fitting costs a little; 0.2 was the most seen in good fits.
LOWEST_STATISTIC = -0.01
LOWEST_STATISTIC_LOW_MEAN = -0.5
# In units of the statistic. Good fits by the second optimizer stay below 0.03.
MAX_NEWTON_GAIN = 0.1


def _total(rows: Iterable[FloatArray]) -> FloatArray:
    """Add rows one after another, so the rounding does not depend on their length."""
    iterator = iter(rows)
    result = next(iterator).copy()
    for row in iterator:
        result += row
    return result


class BlockDesign:
    """A model with one effect per sample and a few exon-specific columns.

    ``exon_columns`` has one row per sample and holds the columns that apply only to
    the other bins of the gene, as DEXSeq keeps them after dropping dependent columns.
    The full matrix is intercept, samples 2 to n, exonthis and these columns. Each
    sample effect appears in two observations only, so all of them are eliminated
    exactly and only a small system per bin remains.
    """

    def __init__(self, exon_columns: FloatArray) -> None:
        n, extra = exon_columns.shape
        self.n_samples = n
        self.size = extra + 2
        self.n_coefficients = n + 1 + extra
        this = np.column_stack((np.ones(n), np.ones(n), np.zeros((n, extra))))
        others = np.column_stack((np.ones(n), np.zeros(n), exon_columns))
        self.small = np.vstack((this, others))
        samples = np.vstack((np.eye(n)[:, 1:], np.eye(n)[:, 1:]))
        self.matrix = np.column_stack((np.ones(2 * n), samples, self.small[:, 1:]))
        # Entries of the reduced normal matrix as (row, factor) lists. Row j > 0 of
        # the first kind is the harmonic weight of sample j, row 0 and n are the two
        # weights of the first sample, which has no effect of its own.
        self.pairs = [(a, b) for a in range(self.size) for b in range(a + 1)]
        difference = this - others
        self.entries = {}
        self.ridge_entries = {}
        for a, b in self.pairs:
            first = [(0, this[0, a] * this[0, b]), (n, others[0, a] * others[0, b])]
            first += [(j, difference[j, a] * difference[j, b]) for j in range(1, n)]
            self.entries[a, b] = [(j, f) for j, f in first if f]
            second = [(j, this[j, a] * this[j, b]) for j in range(1, n)]
            second += [(n + j, others[j, a] * others[j, b]) for j in range(1, n)]
            self.ridge_entries[a, b] = [(j, f) for j, f in second if f]

    @staticmethod
    def _combine(rows: FloatArray, entries: list[tuple[int, float]]) -> FloatArray | float:
        if not entries:
            return 0.0
        return _total(rows[j] if f == 1 else f * rows[j] for j, f in entries)

    def _harmonic(self, weights: FloatArray, sums: FloatArray) -> FloatArray:
        """Weights of the difference between this and other bins within each sample."""
        n = self.n_samples
        rows = weights[: n + 1].copy()
        rows[1:n] = weights[1:n] * weights[n + 1 :] / sums
        return rows

    def _reduced(self, rows: FloatArray) -> dict:
        return {pair: self._combine(rows, self.entries[pair]) for pair in self.pairs}

    def _cholesky(self, matrix: dict) -> dict:
        lower = {}
        for a, b in self.pairs:
            value = matrix[a, b]
            for k in range(b):
                value = value - lower[a, k] * lower[b, k]
            lower[a, b] = np.sqrt(value) if a == b else value / lower[b, b]
        # pairs are ordered by row, so every entry used above is already known.
        return lower

    def _substitute(self, lower: dict, right: list) -> list:
        x = list(right)
        for a in range(self.size):
            for k in range(a):
                x[a] = x[a] - lower[a, k] * x[k]
            x[a] = x[a] / lower[a, a]
        for a in reversed(range(self.size)):
            for k in range(a + 1, self.size):
                x[a] = x[a] - lower[k, a] * x[k]
            x[a] = x[a] / lower[a, a]
        return x

    def solve(
        self, weights: FloatArray, response: FloatArray, ridge: float
    ) -> tuple[FloatArray, FloatArray]:
        """Weighted ridge least squares. Return coefficients and the linear predictor."""
        n = self.n_samples
        this, others = weights[1:n], weights[n + 1 :]
        sums = this + others + ridge
        reduced = self._reduced(self._harmonic(weights, sums))
        if ridge:
            scaled = np.zeros_like(weights)
            scaled[1:n] = ridge * this / sums
            scaled[n + 1 :] = ridge * others / sums
            for a, b in self.pairs:
                reduced[a, b] = reduced[a, b] + self._combine(scaled, self.ridge_entries[a, b])
                if a == b:
                    reduced[a, b] = reduced[a, b] + ridge
        product = weights * response
        sample = (product[1:n] + product[n + 1 :]) / sums
        product[1:n] -= this * sample
        product[n + 1 :] -= others * sample
        right = [self._combine(product, self._column(a)) for a in range(self.size)]
        exon = self._substitute(self._cholesky(reduced), right)
        predictor = np.empty_like(response)
        for i, row in enumerate(self.small):
            predictor[i] = _total(f * exon[a] for a, f in enumerate(row) if f)
        effect = sample - (this * predictor[1:n] + others * predictor[n + 1 :]) / sums
        predictor[1:n] += effect
        predictor[n + 1 :] += effect
        coefficients = np.vstack((exon[0][None], effect, np.stack(exon[1:])))
        return coefficients, predictor

    def _column(self, a: int) -> list[tuple[int, float]]:
        return [(i, f) for i, f in enumerate(self.small[:, a]) if f]

    def log_determinant(self, weights: FloatArray) -> tuple[FloatArray, FloatArray]:
        """log det(X'WX), and minus its derivative when each weight falls by its square."""
        n = self.n_samples
        sums = weights[1:n] + weights[n + 1 :]
        rows = self._harmonic(weights, sums)
        lower = self._cholesky(self._reduced(rows))
        value = _total(np.log(row) for row in sums)
        for a in range(self.size):
            value += 2 * np.log(lower[a, a])
        # Harmonic weights satisfy 1/h = 1/mu1 + 1/mu2 + 2 alpha, hence dh = -2 h^2.
        squares = rows**2
        squares[1:n] *= 2
        slope = self._reduced(squares)
        derivative = _total((weights[1:n] ** 2 + weights[n + 1 :] ** 2) / sums)
        unit = np.zeros_like(value)
        for b in range(self.size):
            right = [unit + 1 if a == b else unit for a in range(self.size)]
            column = self._substitute(lower, right)
            for a in range(self.size):
                derivative += column[a] * slope[max(a, b), min(a, b)]
        return value, derivative


@dataclass
class GLMFit:
    """Fitted means of one model for a batch of bins."""

    coefficients: FloatArray
    mean: FloatArray
    converged: BoolArray
    optimized: BoolArray


def optimize_bin(
    y: FloatArray, matrix: FloatArray, factors: FloatArray, alpha: float, start: FloatArray
) -> tuple[FloatArray, FloatArray, bool]:
    """DESeq2's fallback: L-BFGS-B on log2 coefficients with R's numeric gradient.

    The optimizer can report success far from the optimum. The fit counts as converged only
    if no coefficient is at its limit and another Newton step would gain almost nothing.
    """
    limit = MAX_COEFFICIENT
    size = 1 / alpha
    constant = np.sum(gammaln(y + size) - gammaln(size) - gammaln(y + 1))
    constant -= 0.5 * len(start) * np.log(2 * np.pi / RIDGE_LOG2)
    steps = np.eye(len(start))

    def objective(beta: FloatArray) -> FloatArray:
        """Negative log posterior of one set of coefficients, or of one set per row."""
        with np.errstate(all="ignore"):
            mean = factors * 2.0 ** (beta @ matrix.T)
            fitted = np.where(y > 0, y * np.log(alpha * mean), 0.0)
            likelihood = np.sum(fitted - (y + size) * np.log1p(alpha * mean), axis=-1)
            value = 0.5 * RIDGE_LOG2 * np.sum(beta**2, axis=-1) - likelihood - constant
        return np.where(np.isfinite(value), value, 1e300)

    def gradient(beta: FloatArray) -> FloatArray:
        above = np.minimum(beta + 1e-3, limit)
        below = np.maximum(beta - 1e-3, -limit)
        values = objective(beta + np.vstack((steps * (above - beta), steps * (below - beta))))
        return (values[: len(beta)] - values[len(beta) :]) / (above - below)

    result = minimize(
        lambda beta: float(objective(beta)),
        start,
        jac=gradient,
        method="L-BFGS-B",
        bounds=[(-limit, limit)] * len(start),
        options={
            "maxcor": 5,
            "ftol": 1e7 * np.finfo(float).eps,
            "gtol": 0.0,
            # R stops after the iteration that exceeds its limit of 100.
            "maxiter": MAX_ITERATIONS + 1,
        },
    )
    mean = factors * 2.0 ** (matrix @ result.x)
    beta = result.x * LOG2
    settled = result.status == 0 and np.abs(result.x).max() < limit
    settled = settled and _newton_gain(y, matrix, mean, alpha, beta) < MAX_NEWTON_GAIN
    return beta, mean, bool(settled)


def _newton_gain(
    y: FloatArray, matrix: FloatArray, mean: FloatArray, alpha: float, beta: FloatArray
) -> float:
    """Twice the log posterior that one more Fisher scoring step is expected to gain."""
    if not np.isfinite(mean).all():
        return np.inf
    weights = mean / (1 + alpha * mean)
    score = matrix.T @ ((y - mean) / (1 + alpha * mean)) - RIDGE * beta
    information = matrix.T @ (weights[:, None] * matrix) + RIDGE * np.eye(len(beta))
    return float(score @ np.linalg.lstsq(information, score, rcond=None)[0])


def fit_glm(
    y: FloatArray, design: BlockDesign, log_factors: FloatArray, alpha: FloatArray
) -> GLMFit:
    """Ridge Fisher scoring with fitted means held at 0.5 or more inside the iterations.

    ``mean`` holds the fitted means without that floor. Bins that do not converge, or
    reach a coefficient above 30, are fitted again by :func:`optimize_bin`.
    """
    n_bins = y.shape[1]
    offset = log_factors[:, None]
    floor = np.log(MIN_MEAN)
    start, predictor = design.solve(np.ones_like(y), np.log(y / np.exp(offset) + 0.1), 0.0)
    coefficients = start.copy()
    mean = np.exp(predictor + offset)
    converged = np.zeros(n_bins, dtype=bool)
    # The part of the deviance that does not depend on the fitted means.
    size = 1 / alpha
    constant = _total(gammaln(row + size) - gammaln(row + 1) for row in y) - len(y) * gammaln(size)
    active = np.arange(n_bins)
    counts, disp, logs = y, alpha, np.maximum(predictor + offset, floor)
    previous = np.zeros(n_bins)
    for iteration in range(MAX_ITERATIONS):
        fitted = np.exp(logs)
        weights = fitted / (1 + disp * fitted)
        response = logs - offset + (counts - fitted) / fitted
        with np.errstate(all="ignore"):
            beta, predictor = design.solve(weights, response, RIDGE)
            raw = np.exp(predictor + offset)
            logs = np.maximum(predictor + offset, floor)
            coefficients[:, active] = beta
            mean[:, active] = raw
            log_disp, size = np.log(disp), 1 / disp
            varying = -2 * _total(
                c * (row + log_disp) - (c + size) * np.log1p(disp * np.exp(row))
                for c, row in zip(counts, logs, strict=True)
            )
            deviance = varying - 2 * constant[active]
            change = np.abs(deviance - previous) / (np.abs(deviance) + 0.1)
        failed = np.any(np.abs(beta) > MAX_COEFFICIENT, axis=0) | np.isnan(change)
        # DESeq2 counts the last allowed iteration as a failure even if it converged.
        done = ~failed & (0 < iteration < MAX_ITERATIONS - 1) & (change < 1e-8)
        converged[active[done]] = True
        keep = ~(failed | done)
        if not keep.all():
            active = active[keep]
            if not len(active):
                break
            counts, logs, disp, deviance = (
                counts[:, keep],
                logs[:, keep],
                disp[keep],
                deviance[keep],
            )
        previous = deviance
    retry = np.flatnonzero(~converged | ~np.isfinite(coefficients).all(axis=0))
    factors = np.exp(log_factors)
    for i in retry:
        beta = coefficients[:, i] / LOG2
        if not (np.isfinite(beta).all() and np.all(np.abs(beta) < MAX_COEFFICIENT)):
            # DESeq2 1.52.0 passes these natural-log values as log2 values. The minimum is
            # the same, but the optimizer may stop short of it, so the start matters.
            beta = start[:, i]
        coefficients[:, i], mean[:, i], converged[i] = optimize_bin(
            y[:, i], design.matrix, factors, float(alpha[i]), beta
        )
    optimized = np.zeros(n_bins, dtype=bool)
    optimized[retry] = True
    return GLMFit(coefficients, mean, converged, optimized)


def _posterior(
    log_alpha: FloatArray,
    y: FloatArray,
    mean: FloatArray,
    design: BlockDesign,
    prior: tuple[FloatArray, float] | None,
) -> tuple[FloatArray, FloatArray]:
    """Cox-Reid adjusted log posterior of log dispersion, and its derivative."""
    alpha = np.exp(log_alpha)
    size = 1 / alpha
    scaled = alpha * mean
    logs = np.log1p(scaled)
    value = _total(
        gammaln(c + size) - size * log - c * np.log(m + size)
        for c, m, log in zip(y, mean, logs, strict=True)
    )
    value -= len(y) * gammaln(size)
    score = _total(
        log - s / (1 + s) - digamma(c + size) + c / (m + size)
        for c, m, s, log in zip(y, mean, scaled, logs, strict=True)
    )
    score = size * (score + len(y) * digamma(size))
    determinant, slope = design.log_determinant(mean / (1 + scaled))
    value -= 0.5 * determinant
    score += 0.5 * alpha * slope
    if prior is not None:
        centre, variance = prior
        value -= 0.5 * (log_alpha - centre) ** 2 / variance
        score -= (log_alpha - centre) / variance
    return value, score


def search_dispersion(
    initial: FloatArray,
    y: FloatArray,
    mean: FloatArray,
    design: BlockDesign,
    prior: tuple[FloatArray, float] | None = None,
) -> tuple[FloatArray, NDArray[np.int64]]:
    """DESeq2's Armijo line search. Return log dispersions and iteration counts."""
    lowest = np.log(MIN_DISPERSION / 10)
    position = np.log(initial)
    result = position.copy()
    iterations = np.full(len(initial), MAX_ITERATIONS)
    active = np.arange(len(initial))
    value, score = _posterior(position, y, mean, design, prior)
    kappa = np.ones(len(initial))
    accepted = np.zeros(len(initial), dtype=np.int64)
    for iteration in range(1, MAX_ITERATIONS + 1):
        with np.errstate(divide="ignore", invalid="ignore"):
            proposal = position + kappa * score
            kappa = np.where(proposal < -30, (-30 - position) / score, kappa)
            kappa = np.where(proposal > 10, (10 - position) / score, kappa)
        proposal = position + kappa * score
        new_value, new_score = _posterior(proposal, y, mean, design, prior)
        accept = -new_value <= -value - kappa * 1e-4 * score**2
        stop = accept & ((new_value - value < 1e-6) | (proposal < lowest))
        accepted += accept
        position = np.where(accept, proposal, position)
        value = np.where(accept, new_value, value)
        score = np.where(accept, new_score, score)
        kappa = np.where(accept, np.minimum(kappa * 1.1, 1.0), kappa / 2)
        kappa = np.where(accept & (accepted % 5 == 0), kappa / 2, kappa)
        if stop.any():
            result[active[stop]] = position[stop]
            iterations[active[stop]] = iteration
            keep = ~stop
            active = active[keep]
            if not len(active):
                return result, iterations
            position, value, score, kappa, accepted = (
                v[keep] for v in (position, value, score, kappa, accepted)
            )
            y, mean = y[:, keep], mean[:, keep]
            if prior is not None:
                prior = prior[0][keep], prior[1]
    result[active] = position
    return result, iterations


def grid_dispersion(
    y: FloatArray,
    mean: FloatArray,
    design: BlockDesign,
    prior: tuple[FloatArray, float] | None = None,
) -> FloatArray:
    """DESeq2's two-stage grid of 20 points. Return log dispersions."""
    n_bins = y.shape[1]
    grid = np.linspace(np.log(MIN_DISPERSION), np.log(maximum_dispersion(design)), 20)
    step = grid[1] - grid[0]
    coarse = np.stack([_posterior(np.full(n_bins, a), y, mean, design, prior)[0] for a in grid])
    centre = grid[np.argmax(coarse, axis=0)]
    fine = np.linspace(centre - step, centre + step, 20)
    values = np.stack([_posterior(a, y, mean, design, prior)[0] for a in fine])
    return fine[np.argmax(values, axis=0), np.arange(n_bins)]


def maximum_dispersion(design: BlockDesign) -> float:
    return float(max(10, 2 * design.n_samples))


@dataclass
class RawDispersion:
    """First dispersion estimates with the fitted means that shrinkage reuses."""

    dispersion: FloatArray
    mean: FloatArray
    grid: BoolArray


def raw_dispersion(y: FloatArray, design: BlockDesign, log_factors: FloatArray) -> RawDispersion:
    """Alternate fitted means and dispersion as DEXSeq does, for at most ten rounds."""
    n_rows, n_bins = y.shape
    factors = np.exp(log_factors)[:, None]
    maximum = maximum_dispersion(design)
    normalized = y / factors
    linear = np.maximum(design.solve(np.ones_like(y), normalized, 0.0)[1], 1)
    rough = _total(((normalized - linear) ** 2 - linear) / linear**2)
    rough = np.maximum(rough / (n_rows - design.n_coefficients), 0)
    average = _total(normalized) / n_rows
    variance = _total((normalized - average) ** 2) / (n_rows - 1)
    moments = (variance - np.mean(1 / factors) * average) / average**2
    alpha = np.clip(np.minimum(rough, moments), MIN_DISPERSION, maximum)
    mean = np.empty_like(y)
    iterations = np.zeros(n_bins, dtype=np.int64)
    active = np.arange(n_bins)
    for _ in range(10):
        counts = y[:, active]
        fit = fit_glm(counts, design, log_factors, alpha[active])
        fitted = np.maximum(fit.mean, MIN_MEAN)
        mean[:, active] = fitted
        found, iterations[active] = search_dispersion(alpha[active], counts, fitted, design)
        new = np.minimum(np.exp(found), maximum)
        moved = np.abs(np.log(new) - np.log(alpha[active])) > 0.05
        alpha[active] = new
        active = active[moved]
        if not len(active):
            break
    # One iteration means that the first full step was accepted without real gain.
    grid = ((iterations == 1) | (iterations == MAX_ITERATIONS)) & (alpha > 10 * MIN_DISPERSION)
    if grid.any():
        alpha[grid] = np.exp(grid_dispersion(y[:, grid], mean[:, grid], design))
    return RawDispersion(np.clip(alpha, MIN_DISPERSION, maximum), mean, grid)


def shrink_dispersion(
    y: FloatArray,
    design: BlockDesign,
    mean: FloatArray,
    raw: FloatArray,
    trend: FloatArray,
    residual_variance: float,
    prior_variance: float,
) -> tuple[FloatArray, BoolArray]:
    """Shrink towards the trend. High outliers keep their raw estimate."""
    maximum = maximum_dispersion(design)
    prior = np.log(trend), prior_variance
    initial = np.where(raw > 0.1 * trend, raw, trend)
    found, iterations = search_dispersion(initial, y, mean, design, prior)
    refit = iterations == MAX_ITERATIONS
    if refit.any():
        found[refit] = grid_dispersion(
            y[:, refit], mean[:, refit], design, (prior[0][refit], prior_variance)
        )
    outlier = np.log(raw) > prior[0] + 2 * np.sqrt(residual_variance)
    final = np.where(outlier, raw, np.clip(np.exp(found), MIN_DISPERSION, maximum))
    # DEXSeq caps the final value at the number of columns, twice the samples.
    return np.minimum(final, 2 * design.n_samples), outlier


@dataclass
class LikelihoodRatio:
    """Test statistics of one batch with the fits they come from."""

    statistic: FloatArray
    coefficients: FloatArray
    minimum_mean: FloatArray
    converged: BoolArray
    optimized: BoolArray


def likelihood_ratio(
    y: FloatArray,
    full: BlockDesign,
    reduced: BlockDesign,
    log_factors: FloatArray,
    alpha: FloatArray,
) -> LikelihoodRatio:
    """Twice the log-likelihood difference between two fits at the same dispersion.

    A clearly negative statistic shows that a fit failed, whatever the optimizer reported.
    """
    means = []
    fits = [fit_glm(y, design, log_factors, alpha) for design in (full, reduced)]
    for fit in fits:
        # DESeq2 applies the floor to the likelihood only for fits by the optimizer.
        means.append(np.where(fit.optimized, np.maximum(fit.mean, MIN_MEAN), fit.mean))
    with np.errstate(divide="ignore", invalid="ignore"):
        statistic = 2 * _total(
            np.where(c > 0, c * np.log(a / b), 0.0)
            - (c + 1 / alpha) * (np.log1p(alpha * a) - np.log1p(alpha * b))
            for c, a, b in zip(y, *means, strict=True)
        )
    lowest = np.minimum(fits[0].mean.min(axis=0), fits[1].mean.min(axis=0))
    tolerance = np.where(lowest < MIN_MEAN, LOWEST_STATISTIC_LOW_MEAN, LOWEST_STATISTIC)
    return LikelihoodRatio(
        statistic,
        fits[0].coefficients,
        lowest,
        fits[0].converged & fits[1].converged & ~(statistic < tolerance),
        fits[0].optimized | fits[1].optimized,
    )


def batches(n_bins: int) -> Iterator[slice]:
    for start in range(0, n_bins, BATCH_SIZE):
        yield slice(start, start + BATCH_SIZE)
