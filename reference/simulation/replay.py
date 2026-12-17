"""Audit the first raw search step on the same inputs at two decimal precisions."""

import csv
import sys
from decimal import Decimal, localcontext
from math import prod

import numpy as np

from exonara.model import _cr_objective, _design


def posterior(log_alpha, counts, means):
    """Evaluate only dispersion-dependent terms for these small integer counts."""
    size = (-log_alpha).exp()
    weights = [1 / (1 / mu + 1 / size) for mu in means]
    n = len(counts) // 2
    pairs = list(zip(weights[:n], weights[n:], strict=True))
    # Eliminate sample effects from X'WX. The two remaining group-specific
    # exon contrasts have disjoint support and unit change-of-basis determinant.
    det = prod(u + v for u, v in pairs)
    for group in (pairs[: n // 2], pairs[n // 2 :]):
        det *= sum(u * v / (u + v) for u, v in group)
    ll = Decimal(0)
    for k, mu in zip(counts, means, strict=True):
        # Gamma(size+k)/Gamma(size) is a rising factorial.
        rising = prod((size + i for i in range(k)), start=Decimal(1))
        ll += rising.ln() - k * (mu + size).ln() - size * (1 + mu / size).ln()
    return ll - det.ln() / 2


def replay(row):
    counts = list(map(int, row["counts"].split()))
    means = list(map(float, row["mu"].split()))
    start, score = float(row["start"]), float(row["score"])
    design, _ = _design(np.repeat([0, 1], len(counts) // 4))
    args = np.array(counts, dtype=float), design, np.array(means)
    gain = _cr_objective(start, *args) - _cr_objective(start + score, *args)
    values = []
    for digits in (40, 70):
        with localcontext() as ctx:
            ctx.prec = digits
            base = Decimal(start)
            inputs = counts, list(map(Decimal, means))
            delta = posterior(base + Decimal(score), *inputs) - posterior(base, *inputs)
            values.append(float(delta))
    if values[0] != values[1]:
        raise ArithmeticError("Decimal replays disagree")
    return row["seed"], row["id"], float(row["gain"]), gain, values[0], 1e-4 * score**2


if __name__ == "__main__":
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(["seed", "id", "R", "Python", "decimal", "required_gain"])
    with open(sys.argv[1], newline="") as stream:
        writer.writerows(map(replay, csv.DictReader(stream)))
