"""Exon usage per group and log2 fold changes, as DEXSeq's estimateExonFoldChanges."""

from typing import TYPE_CHECKING

import numpy as np
import pandas as pd
from pandas.api.types import is_bool_dtype, is_numeric_dtype

from exonara._design import _levels
from exonara._labels import aligned, first_labels
from exonara._usage import MAX_ROWS, Usage, exon_usage, stabilize

if TYPE_CHECKING:
    from exonara.model import DEUResult


def _groups(result: "DEUResult", by: pd.Series | None, reference: object | None):
    """Group number of each sample and the group names, reference first."""
    samples = result.counts.columns
    if by is None:
        values = result.condition
        if is_numeric_dtype(values.dtype):
            values = values.astype(int)  # 0 and 1, also if given as truth values
        levels = _levels(values)
        first = next(level for level in levels if str(level) == result.diagnostics["reference"])
        reference = first if reference is None else reference
    else:
        values = aligned(by, samples, "by")
        if is_numeric_dtype(values.dtype) and not is_bool_dtype(values.dtype):
            raise ValueError(
                "by must name groups, not numbers; fold changes along a numeric variable are "
                "not supported. Convert group numbers to text"
            )
        levels = _levels(values)
        if len(levels) < 2:
            raise ValueError("by must have at least two groups")
    if reference is not None:
        if reference not in levels:
            raise ValueError(f"reference {reference!r} is not one of the groups: {levels}")
        levels = [reference, *(level for level in levels if level != reference)]
    numbers = values.astype(object).map({level: i for i, level in enumerate(levels)})
    return numbers.to_numpy(dtype=int), [str(level) for level in levels]


def result_table(result: "DEUResult") -> pd.DataFrame:
    """The result table in the order of the counts, however the user has sorted it."""
    if result.counts is None or result.condition is None:
        raise ValueError("this result does not hold its counts; make it with test_deu")
    index, labels = result.counts.index, result.table.index
    if labels.equals(index):
        return result.table
    missing = index.difference(labels, sort=False)
    if len(missing) or len(labels) != len(index):
        found = f"it lacks {first_labels(list(missing))}" if len(missing) else "it has other rows"
        raise ValueError(
            f"result.table must have one row for every row of result.counts, but {found}; "
            "keep the whole table there and select rows from a copy"
        )
    return result.table.loc[index]


def group_usage(
    result: "DEUResult",
    by: pd.Series | None = None,
    reference: object | None = None,
    max_rows: float | None = MAX_ROWS,
    rows: np.ndarray | None = None,
) -> tuple[Usage, np.ndarray, list[str], np.ndarray]:
    """Usage on the log scale, the bins it belongs to, the group names and their numbers.

    Bins are numbered as in ``result.counts``. ``rows`` limits the work to complete genes.
    """
    table = result_table(result)
    if max_rows is not None and not max_rows >= 0:
        raise ValueError("max_rows must be zero or more, or None")
    groups, levels = _groups(result, by, reference)
    # A fixed order makes the results independent of the order of the columns.
    order = sorted(range(len(groups)), key=lambda i: str(result.counts.columns[i]))
    counts = result.counts.iloc[:, order]
    if rows is not None:
        counts, table = counts.iloc[rows], table.iloc[rows]
    data = counts.to_numpy(dtype=float).T
    codes = pd.factorize(table.gene_id)[0]
    totals = np.stack([np.bincount(codes, weights=row) for row in data])
    others = totals[:, codes] - data
    used = np.flatnonzero((data.sum(axis=0) > 0) & (others.sum(axis=0) > 0))
    usage = exon_usage(
        data[:, used],
        others[:, used],
        codes[used],
        result.size_factors.to_numpy(dtype=float)[order],
        table.dispersion.to_numpy(dtype=float)[used],
        groups[order],
        max_rows,
    )
    return usage, used, levels, groups


def estimate_fold_changes(
    result: "DEUResult",
    by: pd.Series | None = None,
    *,
    reference: object | None = None,
    max_rows: float | None = MAX_ROWS,
) -> pd.DataFrame:
    """Exon usage in each group and log2 fold changes against a reference group.

    These are DEXSeq's exon fold changes: how much the use of an exon changes relative to
    the whole gene. ``test_deu`` adds the ones for the condition to its table as
    ``log2_fold_change``. Call this function for the usage in each group, for another
    reference group or for another variable.

    Parameters
    ----------
    result
        What ``test_deu`` returned.
    by
        Group of each sample, if not the tested condition. It must be text or categories.
        As in DEXSeq, only this variable enters the fit, not the other ones.
    reference
        Group that the others are compared with. By default the reference of the test, or
        the first group of ``by``.
    max_rows
        Genes with ``max_rows / number_of_samples`` tested exons or more are measured
        against the sum of their other exons, a slightly different quantity. DEXSeq does
        this to save time. With ``None`` all genes are measured alike, which takes no longer
        here.

    Returns
    -------
    One row per exon of ``result.table``. ``usage_*`` columns are on DEXSeq's
    variance-stabilized scale. ``log2fold_A_B`` compares group A with B. It is infinite if
    the exon has no reads in one of the two groups. It is missing for exons that were not
    tested, against a group without any read in the gene, and for an exon that is the only
    one of its gene to have reads in every group, because nothing is left to compare it
    with. Look at the counts and at ``zero_group`` in ``result.table.status``.
    """
    usage, used, levels, _ = group_usage(result, by, reference, max_rows)
    with np.errstate(over="ignore"):
        shown = stabilize(np.exp(usage.log_usage), result.diagnostics.get("dispersion_trend"))
    folds = usage.log2_fold(0)
    columns = [(f"usage_{level}", shown[i]) for i, level in enumerate(levels)]
    columns += [
        (f"log2fold_{level}_{levels[0]}", folds[i]) for i, level in enumerate(levels) if i > 0
    ]
    output = pd.DataFrame(index=result.counts.index)
    for name, values in columns:
        filled = np.full(len(output), np.nan)
        filled[used] = values
        output[name] = filled
    return output.loc[result.table.index]
