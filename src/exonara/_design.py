"""Exon-specific model columns from a condition and a table of covariates.

The models are DEXSeq's ~ sample + exon + covariate:exon + condition:exon and the same
without condition:exon. Text and categories use R's treatment coding. Numeric covariates
are centered and divided by their standard deviation. That leaves the model and the test
unchanged, but a year or an age far from zero would otherwise need huge coefficients that
the optimizers cannot reach.
"""

from dataclasses import dataclass

import numpy as np
import pandas as pd
from pandas.api.types import is_bool_dtype, is_numeric_dtype

from exonara._fit import BlockDesign, FloatArray


@dataclass
class Design:
    """Full and reduced model, and what the tested coefficients mean."""

    full: BlockDesign
    reduced: BlockDesign
    groups: np.ndarray
    reference: str
    levels: list[str]

    @property
    def residual_df(self) -> int:
        return 2 * self.full.n_samples - self.full.n_coefficients

    @property
    def test_df(self) -> int:
        return self.full.n_coefficients - self.reduced.n_coefficients


def _levels(values: pd.Series) -> list:
    """Categories in their own order, or the sorted distinct values."""
    present = set(values)
    if isinstance(values.dtype, pd.CategoricalDtype):
        return [level for level in values.cat.categories if level in present]
    return sorted(present, key=lambda level: (str(level), type(level).__name__))


def _treatment(values: pd.Series, levels: list) -> FloatArray:
    plain = values.astype(object).to_numpy()
    return np.column_stack([plain == level for level in levels[1:]]).astype(float)


def _condition(condition: pd.Series, reference: object | None) -> tuple[np.ndarray, list]:
    """Group number of each sample and the group labels, reference first."""
    if is_numeric_dtype(condition.dtype):
        if reference is not None:
            raise ValueError("reference applies to a text or categorical condition only")
        if set(condition.astype(float)) != {0.0, 1.0}:
            raise ValueError(
                "a numeric condition must be 0/1 with at least two samples per condition; "
                "use text or categories for named or additional groups"
            )
        levels = [0, 1]
        groups = condition.astype(int).to_numpy()
    else:
        levels = _levels(condition)
        if len(levels) < 2:
            raise ValueError("condition must have at least two groups")
        if reference is not None:
            if reference not in levels:
                raise ValueError(f"reference {reference!r} is not a group of condition: {levels}")
            levels = [reference, *(level for level in levels if level != reference)]
        groups = condition.astype(object).map({level: i for i, level in enumerate(levels)})
        groups = groups.to_numpy(dtype=int)
    small = [str(levels[i]) for i, n in enumerate(np.bincount(groups)) if n < 2]
    if small:
        raise ValueError(
            "condition needs at least two samples per condition; only one in " + ", ".join(small)
        )
    return groups, levels


def _covariate(name: str, values: pd.Series) -> FloatArray:
    if values.isna().any():
        raise ValueError(f"covariate {name!r} has missing values")
    if is_numeric_dtype(values.dtype) and not is_bool_dtype(values.dtype):
        column = values.to_numpy(dtype=float)
        if not np.isfinite(column).all():
            raise ValueError(f"covariate {name!r} must be finite")
        # A smaller spread cannot be told from rounding of the values.
        if np.ptp(column) <= 1e-12 * np.abs(column).max():
            raise ValueError(f"covariate {name!r} is the same in every sample")
        return ((column - column.mean()) / column.std(ddof=1))[:, None]
    levels = _levels(values)
    if len(levels) < 2:
        raise ValueError(f"covariate {name!r} is the same in every sample")
    return _treatment(values, levels)


def _explained(columns: FloatArray, by: list[FloatArray]) -> bool:
    """Whether any column depends linearly on the columns before it, with R's tolerance."""
    basis: list[FloatArray] = []
    known = np.column_stack((np.ones(len(columns)), *by))
    for i, column in enumerate(np.column_stack((known, columns)).T):
        rest = column.copy()
        for _ in range(2):
            for direction in basis:
                rest -= direction * (direction @ rest)
        size = np.linalg.norm(rest)
        if size > 1e-7 * np.linalg.norm(column):
            basis.append(rest / size)
        elif i >= known.shape[1]:
            return True
    return False


def _require_independent(name: str, columns: FloatArray, others: dict[str, FloatArray]) -> None:
    if not _explained(columns, list(others.values())):
        return
    alone = [other for other, values in others.items() if _explained(columns, [values])]
    culprits = ", ".join(repr(other) for other in (alone or others))
    raise ValueError(
        f"{name} is confounded with {culprits}: the design cannot separate their effects. "
        "Remove one of them or use other samples"
    )


def build_design(
    condition: pd.Series, covariates: pd.DataFrame | None, reference: object | None
) -> Design:
    """Build both models for samples in the order of ``condition``."""
    groups, levels = _condition(condition, reference)
    columns: dict[str, FloatArray] = {}
    if covariates is not None:
        for name in covariates.columns:
            values = _covariate(name, covariates[name])
            _require_independent(f"covariate {name!r}", values, columns)
            columns[name] = values
    tested = np.column_stack([groups == i for i in range(1, len(levels))]).astype(float)
    _require_independent("condition", tested, columns)
    n = len(condition)
    blocks = np.column_stack((np.empty((n, 0)), *columns.values()))
    design = Design(
        BlockDesign(np.column_stack((blocks, tested))),
        BlockDesign(blocks),
        groups,
        str(levels[0]),
        [str(level) for level in levels],
    )
    if design.residual_df < 1:
        raise ValueError(
            f"{n} samples leave no replicates for the {tested.shape[1] + blocks.shape[1]} "
            "exon-specific coefficients of condition and covariates"
        )
    return design
