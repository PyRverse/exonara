"""Differential exon usage: annotation, count files, test, fold changes and figures."""

from exonara.annotation import flatten_annotation, read_annotation
from exonara.fold_changes import estimate_fold_changes
from exonara.model import DEUResult, estimate_size_factors, test_deu
from exonara.plots import plot_deu
from exonara.readers import ExonCounts, read_featurecounts, read_htseq

__version__ = "0.2.0.dev0"
__all__ = [
    "DEUResult",
    "ExonCounts",
    "estimate_fold_changes",
    "estimate_size_factors",
    "flatten_annotation",
    "plot_deu",
    "read_annotation",
    "read_featurecounts",
    "read_htseq",
    "test_deu",
]
