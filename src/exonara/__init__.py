"""Differential exon usage from prepared count tables; research release candidate."""

from exonara.model import DEUResult, estimate_size_factors, test_deu

__version__ = "0.1.0rc1"
__all__ = ["DEUResult", "estimate_size_factors", "test_deu"]
