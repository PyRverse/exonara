"""Matching of sample and exon labels, with errors that name them."""

import pandas as pd


def first_labels(labels: list) -> str:
    """Name the first three labels and count the rest, for error messages."""
    shown = ", ".join(repr(label) for label in labels[:3])
    return shown if len(labels) <= 3 else f"{shown} and {len(labels) - 3} more"


def match_labels(labels: pd.Index, index: pd.Index, name: str) -> None:
    given, wanted = set(labels), set(index)
    if len(labels) != len(index) or given != wanted:
        message = f"{name} identifiers must exactly match the corresponding count axis"
        missing = [label for label in index if label not in given]
        unexpected = [label for label in labels if label not in wanted]
        if missing:
            message += f"; missing from {name}: {first_labels(missing)}"
        if unexpected:
            message += f"; not in counts: {first_labels(unexpected)}"
        raise ValueError(message)


def aligned(series: pd.Series, index: pd.Index, name: str) -> pd.Series:
    if not isinstance(series, pd.Series) or not series.index.is_unique:
        raise ValueError(f"{name} must be a Series with unique identifiers")
    match_labels(series.index, index, name)
    result = series.reindex(index)
    if result.isna().any():
        raise ValueError(f"{name} cannot contain missing values")
    return result
