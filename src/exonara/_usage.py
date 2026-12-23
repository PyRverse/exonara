"""Exon usage and fold changes from one negative-binomial fit per gene.

The quantities follow DEXSeq 1.58.0 (GPL >= 3): estimateExonFoldChanges in R/core.R and
balanceExons and getEffectsForPlotting in R/coef_handling.R. See NOTICE and PROVENANCE.md.

DEXSeq fits ``count ~ group * exon`` with known dispersions. That model has one free mean
for every exon and group, so the gene-wide fit falls apart into one equation per mean. It is
solved here for all of them at once by a safeguarded Newton method, written for this
package. DEXSeq uses the fitting code of the R package statmod instead, which was not used.
"""

from dataclasses import dataclass

import numpy as np

from exonara._fit import FloatArray

# DEXSeq's maxRowsMF: genes with this many counts or more get the simpler model.
MAX_ROWS = 2400


def fitted_means(y: FloatArray, factors: FloatArray, alpha: FloatArray) -> FloatArray:
    """Maximum-likelihood mean of each column at the common scale, for known dispersions.

    ``y`` has one row per sample. The log-likelihood is concave in the log mean, and its
    maximum lies between the smallest and the largest normalized count.
    """
    scaled = y / factors[:, None]
    result = scaled.mean(axis=0)
    active = np.flatnonzero(result > 0)
    if not len(active):
        return result
    low, high = scaled.min(axis=0)[active], scaled.max(axis=0)[active]
    mean = result[active]
    for _ in range(100):
        score = np.zeros(len(active))
        information = np.zeros(len(active))
        for counts, factor in zip(y, factors, strict=True):
            expected = factor * mean
            spread = 1 + alpha[active] * expected
            score += (counts[active] - expected) / spread
            information += expected * (1 + alpha[active] * counts[active]) / spread**2
        low = np.where(score > 0, mean, low)
        high = np.where(score < 0, mean, high)
        proposal = mean * np.exp(np.clip(score / information, -5, 5))
        proposal = np.where((proposal < low) | (proposal > high), (low + high) / 2, proposal)
        result[active] = proposal
        moving = np.abs(proposal - mean) > 1e-12 * mean
        if not moving.any():
            return result
        active, mean = active[moving], proposal[moving]
        low, high = low[moving], high[moving]
    return result


@dataclass
class Usage:
    """Log usage and log expression, with one row per group and one column per exon."""

    log_usage: FloatArray
    log_expression: FloatArray

    def log2_fold(self, reference: int) -> FloatArray:
        """Log2 fold changes against one group. Two empty groups cannot be compared."""
        with np.errstate(invalid="ignore"):
            fold = (self.log_usage - self.log_usage[reference]) / np.log(2)
        # An exon with reads in only one of the groups has a clear direction, even where the
        # level of the gene is unknown because all its exons are like that.
        empty = np.isneginf(self.log_usage)
        found = np.isfinite(self.log_expression)
        fold[empty & found[reference]] = -np.inf
        fold[found & empty[reference]] = np.inf
        return fold


def _gene_level(
    log_means: FloatArray, alpha: FloatArray, codes: np.ndarray, n_genes: int
) -> FloatArray:
    """DEXSeq's level of the gene of each exon in each group: a mean of log exon means.

    The weights are the precisions 1 / (dispersion + 1 / mean) at the geometric mean over
    the groups. This mean, and with it the weight, goes to zero for an exon without reads
    in some group. If that holds for all exons of a gene, the exons with the fewest empty
    groups count, by the ratio in which their weights go to zero.

    An exon that is the only one to count would be compared with itself. Its level is not
    known, so that it gets no usage instead of a fold change of zero.
    """
    empty = np.isneginf(log_means)
    finite = np.where(empty, 0.0, log_means)
    n_empty = empty.sum(axis=0)
    fewest = np.full(n_genes, len(log_means))
    np.minimum.at(fewest, codes, n_empty)
    log_mean = finite.mean(axis=0)
    # An exon that counts although it has an empty group has no dispersion term left.
    largest = np.full(n_genes, -np.inf)
    np.maximum.at(largest, codes, log_mean)
    vanishing = np.exp(log_mean - largest[codes])
    weight = np.where(n_empty == 0, 1 / (alpha + np.exp(-log_mean)), vanishing)
    counting = n_empty == fewest[codes]
    weight = np.where(counting, weight, 0.0)
    total = np.bincount(codes, weights=weight, minlength=n_genes)
    level = np.empty_like(log_means)
    for i, row in enumerate(finite):
        level[i] = (np.bincount(codes, weights=weight * row, minlength=n_genes) / total)[codes]
        # Without reads in an exon that counts, the gene has no known level in this group.
        level[i, np.isin(codes, codes[empty[i] & counting])] = np.nan
    alone = np.bincount(codes, weights=counting, minlength=n_genes) == 1
    level[:, counting & alone[codes]] = np.nan
    return level


def exon_usage(
    y: FloatArray,
    others: FloatArray,
    codes: np.ndarray,
    factors: FloatArray,
    alpha: FloatArray,
    groups: np.ndarray,
    max_rows: float | None,
) -> Usage:
    """Usage of every exon in every group, for the exons in the columns of ``y``.

    ``others`` holds the summed counts of the other exons. It gives the level of the gene
    for genes with ``max_rows`` counts or more, as in DEXSeq.
    """
    codes = np.unique(codes, return_inverse=True)[1]
    n_genes = int(codes.max(initial=-1)) + 1
    n_groups = int(groups.max()) + 1
    log_means = np.empty((n_groups, y.shape[1]))
    level = np.empty_like(log_means)
    large = np.zeros(y.shape[1], dtype=bool)
    if max_rows is not None:
        large = np.bincount(codes, minlength=n_genes)[codes] >= round(max_rows / len(y))
    with np.errstate(divide="ignore"):
        for group in range(n_groups):
            rows = groups == group
            log_means[group] = np.log(fitted_means(y[rows], factors[rows], alpha))
            rest = fitted_means(others[rows][:, large], factors[rows], alpha[large])
            level[group, large] = np.log(rest)
    small = ~large
    if small.any():
        used, inside = np.unique(codes[small], return_inverse=True)
        level[:, small] = _gene_level(log_means[:, small], alpha[small], inside, len(used))
    known = np.isfinite(level)
    centre = np.where(known, level, 0.0).sum(axis=0) / np.maximum(known.sum(axis=0), 1)
    with np.errstate(invalid="ignore"):
        usage = log_means - level + centre
    # An exon without reads has no usage, whatever the level, if its gene has reads.
    for group in range(n_groups):
        rows = groups == group
        expressed = (y[rows] + others[rows]).sum(axis=0) > 0
        usage[group, np.isneginf(log_means[group]) & expressed] = -np.inf
    return Usage(usage, log_means)


def stabilize(values: FloatArray, trend: object) -> FloatArray:
    """DEXSeq's variance-stabilizing transformation of values on the count scale.

    ``trend`` holds the two coefficients of the parametric trend. Without them DEXSeq uses
    log10(x + 1), and so does this function.
    """
    if not isinstance(trend, dict):
        return np.log10(values + 1)
    a, b = trend["asymptotic"], trend["extra_poisson"]
    return 2 / np.sqrt(a) * np.arcsinh(np.sqrt(a * values / (b + 1)))


def unstabilize(values: FloatArray, trend: object) -> FloatArray:
    """The inverse of :func:`stabilize`."""
    if not isinstance(trend, dict):
        return 10**values - 1
    a, b = trend["asymptotic"], trend["extra_poisson"]
    return np.sinh(np.sqrt(a) * values / 2) ** 2 * (b + 1) / a
