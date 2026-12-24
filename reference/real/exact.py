"""Solve the models directly for the bins that the report explains. Exploratory.

Usage: python reference/real/exact.py folds R_DIR DATA_DIR RUN
       python reference/real/exact.py statistic R_DIR DATA_DIR RUN BIN [BIN ...]

R_DIR holds the results of reference/fold_changes/fit.R, and RUN is for example
hnrnpc-condition. Both commands use R's final dispersions.

``folds`` takes the bins whose fold change is further than 1e-6 from DEXSeq's converged fit.
Each fitted mean is the root of one equation, which SciPy's brentq solves here.
``statistic`` maximises both likelihoods of the test with a general optimizer, without a
ridge or a lower limit for the fitted means. It also repeats Exonara's fit without that limit.
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import brentq, minimize
from scipy.stats import chi2, nbinom

from exonara import _fit, estimate_size_factors, test_deu
from exonara._usage import fitted_means

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "fold_changes"))
from compare import empty_bins, from_r_dispersions, load


def exact_mean(y, factors, alpha):
    """Mean at which the score of a negative-binomial sample with known dispersion is zero."""
    if not y.any():
        return 0.0
    scaled = y / factors
    if scaled.min() == scaled.max():
        return scaled[0]
    return brentq(
        lambda mean: np.sum((y - factors * mean) / (1 + alpha * factors * mean)),
        scaled.min(),
        scaled.max(),
        xtol=1e-16,
        rtol=1e-15,
    )


def folds(counts, genes, samples, table, meta):
    ours = from_r_dispersions(counts, genes, samples, table, meta)
    groups = samples[meta["by"]]
    tested, empty, affected = empty_bins(counts, genes, groups)
    factors = estimate_size_factors(counts)
    alpha = table.dispersion.clip(1e-8)
    for name in (n for n in ours if n.startswith("log2fold_")):
        for kind, chosen in (
            ("converged_", tested & ~affected),
            ("limit_", tested & affected & ~empty.any(axis=1)),
        ):
            distance = (ours[name] - table[kind + name]).abs()[chosen]
            outside, judged = (distance > 1e-6).sum(), distance.notna().sum()
            print(f"{name}, {kind[:-1]}: {outside} of {judged} beyond 1e-6")
            for bin_name in distance.index[distance > 1e-6]:
                worst = 0.0
                for group in groups.unique():
                    chosen_samples = groups.index[groups == group]
                    y = counts.loc[bin_name, chosen_samples].to_numpy(float)
                    size = factors[chosen_samples].to_numpy()
                    mean = fitted_means(y[:, None], size, alpha[[bin_name]].to_numpy())[0]
                    exact = exact_mean(y, size, alpha[bin_name])
                    worst = max(worst, abs(mean / exact - 1) if exact else abs(mean))
                print(
                    f"  {bin_name}: {counts.loc[bin_name].sum()} reads, distance from R "
                    f"{distance[bin_name]:.1e}, Exonara's means from the exact ones {worst:.0e}"
                )


def exact_statistic(y, others, factors, alpha, treated):
    """Likelihood-ratio statistic from the best of several starts of L-BFGS-B."""
    n = len(y)

    def loss(beta):
        level = np.exp(np.clip(beta[:n], -30, 30)) * factors
        usage = beta[n] + (beta[n + 1] * treated if len(beta) > n + 1 else 0)
        mean = level * np.exp(np.clip(usage, -30, 30))
        fitted = nbinom.logpmf(y, 1 / alpha, 1 / (1 + alpha * mean)).sum()
        return -fitted - nbinom.logpmf(others, 1 / alpha, 1 / (1 + alpha * level)).sum()

    start = np.append(np.log((others + 0.5) / factors), np.log((y.sum() + 0.1) / others.sum()))
    options = {"maxiter": 5000, "maxfun": 100000, "ftol": 1e-14, "gtol": 1e-9}
    values = [
        min(
            minimize(loss, np.append(start, extra), method="L-BFGS-B", options=options).fun
            for extra in extras
        )
        for extras in ([[]], [[-15.0], [-3.0], [0.0], [3.0]])
    ]
    return 2 * (values[0] - values[1])


def statistic(bins, counts, genes, samples, table, meta):
    dispersions = table.dispersion.fillna(1).clip(1e-8)
    inputs = counts, genes, samples.condition
    usual = test_deu(*inputs, dispersions=dispersions)
    limit = _fit.MIN_MEAN
    _fit.MIN_MEAN = 1e-10
    free = test_deu(*inputs, dispersions=dispersions).table
    _fit.MIN_MEAN = limit
    treated = (samples.condition == samples.condition.unique()[-1]).to_numpy(float)
    rows = {}
    for name in bins:
        y = counts.loc[name].to_numpy(float)
        others = counts[genes == genes[name]].sum().to_numpy(float) - y
        factors = usual.size_factors[counts.columns].to_numpy()
        exact = exact_statistic(y, others, factors, dispersions[name], treated)
        rows[name] = {
            "status": usual.table.status[name],
            "stat": usual.table.stat[name],
            "stat without limit": free.stat[name],
            "stat, direct fit": exact,
            "p-value, direct fit": chi2.sf(max(exact, 0), 1),
        }
    print(pd.DataFrame.from_dict(rows, orient="index").to_string(float_format="%.4f"))


def main(command, reference, data, run, *bins):
    inputs = load([Path(data)], Path(reference), run)
    if command == "folds":
        folds(*inputs)
    else:
        statistic(bins, *inputs)


if __name__ == "__main__":
    main(*sys.argv[1:])
