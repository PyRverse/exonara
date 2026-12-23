"""Differential exon usage from prepared count tables; research release candidate."""

from exonara.model import DEUResult, estimate_size_factors, test_deu

__version__ = "0.2.0.dev0"
__all__ = ["DEUResult", "estimate_size_factors", "test_deu"]
