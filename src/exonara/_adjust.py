"""Independent filtering, Benjamini-Hochberg adjustment and gene-level q-values.

Adapted from DESeq2 1.52.0 (LGPL >= 3, pvalueAdjustment in R/results.R), DEXSeq 1.58.0
(GPL >= 3, R/perGeneQValue.R) and R's lowess (GPL >= 2, src/library/stats/src/lowess.c,
after W. S. Cleveland). See NOTICE and PROVENANCE.md.
"""

from dataclasses import dataclass

import numpy as np
import pandas as pd

from exonara._fit import FloatArray


def benjamini_hochberg(pvalues: FloatArray) -> FloatArray:
    """Adjust the finite p-values. The others stay missing."""
    adjusted = np.full_like(pvalues, np.nan)
    valid = np.flatnonzero(np.isfinite(pvalues))
    order = valid[np.argsort(pvalues[valid], kind="stable")]
    if len(order):
        ranked = pvalues[order] * len(order) / np.arange(1, len(order) + 1)
        adjusted[order] = np.minimum(1, np.minimum.accumulate(ranked[::-1])[::-1])
    return adjusted


def _lowess(x: FloatArray, y: FloatArray, span: float) -> FloatArray:
    """R's lowess for a short, increasing x, where every point is fitted directly."""
    n = len(x)
    neighbours = max(2, min(n, int(span * n + 1e-7)))
    spread = x[-1] - x[0]
    robust = np.ones(n)
    smooth = y.copy()
    for step in range(4):
        left = 0
        for i in range(n):
            while left + neighbours < n and x[i] - x[left] > x[left + neighbours] - x[i]:
                left += 1
            width = max(x[i] - x[left], x[left + neighbours - 1] - x[i])
            distance = np.abs(x - x[i])
            weight = np.where(distance <= 0.001 * width, 1.0, (1 - (distance / width) ** 3) ** 3)
            weight = np.where(distance <= 0.999 * width, weight * robust, 0.0)
            total = weight.sum()
            if total <= 0:
                smooth[i] = y[i]
                continue
            weight /= total
            centre = np.sum(weight * x)
            variance = np.sum(weight * (x - centre) ** 2)
            if np.sqrt(variance) > 0.001 * spread:
                weight *= 1 + (x[i] - centre) / variance * (x - centre)
            smooth[i] = np.sum(weight * y)
        residual = np.abs(y - smooth)
        ordered = np.sort(residual)
        scale = 3 * (ordered[n // 2] + ordered[n - n // 2 - 1])
        if step == 3 or scale < 1e-7 * residual.mean():
            break
        robust = np.where(residual <= 0.001 * scale, 1.0, (1 - (residual / scale) ** 2) ** 2)
        robust[residual > 0.999 * scale] = 0
    return smooth


@dataclass
class Filtered:
    """Adjusted p-values after independent filtering, and the filter that was chosen."""

    adjusted: FloatArray
    threshold: float
    quantile: float


def independent_filter(pvalues: FloatArray, means: FloatArray, alpha: float) -> Filtered:
    """Drop bins below the mean count that gives about the most calls at ``alpha``.

    With ten calls or fewer at every threshold only the lowest one is used, which
    keeps every bin with reads.
    """
    zero = float(np.mean(means == 0))
    if zero == 1:
        return Filtered(benjamini_hochberg(pvalues), 0.0, 0.0)
    quantiles = np.linspace(zero, 0.95 if zero < 0.95 else 1.0, 50)
    thresholds = np.quantile(means, quantiles)

    def adjust(threshold: float) -> FloatArray:
        return benjamini_hochberg(np.where(means >= threshold, pvalues, np.nan))

    calls = np.array([np.sum(adjust(threshold) < alpha) for threshold in thresholds], dtype=float)
    chosen = 0
    if calls.max() > 10:
        smooth = _lowess(quantiles, calls, 0.2)
        residual = (calls - smooth)[calls > 0]
        error = np.sqrt(np.mean(residual**2))
        for limit in (smooth.max() - error, 0.9 * smooth.max(), 0.8 * smooth.max()):
            if (calls > limit).any():
                chosen = int(np.argmax(calls > limit))
                break
    return Filtered(
        adjust(thresholds[chosen]), float(thresholds[chosen]), float(quantiles[chosen])
    )


def gene_qvalues(pvalues: FloatArray, genes: pd.Series, tested: np.ndarray) -> pd.Series:
    """DEXSeq's perGeneQValue: the smallest p-value of each gene, corrected for its bins.

    Only ``tested`` bins count. For a threshold t, a gene with n bins and no real change
    has a p-value of t or less with probability 1 - (1 - t)^n. The sum over genes is the
    expected number of false genes.
    """
    kept = pd.Series(pvalues[tested]).groupby(genes.to_numpy()[tested], sort=False)
    smallest, sizes = kept.min(), kept.size()
    thresholds = np.unique(smallest.to_numpy())
    expected = np.zeros(len(thresholds))
    with np.errstate(divide="ignore"):
        log_keep = np.log1p(-thresholds)
    for size, count in sizes.value_counts().sort_index().items():
        expected -= count * np.expm1(size * log_keep)
    called = np.searchsorted(np.sort(smallest.to_numpy()), thresholds, side="right")
    qvalues = np.minimum(1, expected / np.maximum(called, 1))
    result = qvalues[np.searchsorted(thresholds, smallest.to_numpy())]
    return pd.Series(result, index=pd.Index(smallest.index, name="gene_id"), name="qvalue")
