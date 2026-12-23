# Adapted from DESeq2 1.52.0 (LGPL >= 3; R/fitNbinomGLMs.R and the fitBeta
# routine in src/DESeq2.cpp), conveyed under GPL-3.0-or-later. Original
# authors and revisions are listed in NOTICE and PROVENANCE.md.
"""Experimental DESeq2 dispersion means for single-process simulations only."""

from unittest.mock import patch

import numpy as np
import scalar_model as model
from scalar_model import FloatArray, _Fit, _fit_glm, _log_likelihood, _raw_dispersion


def _dispersion_glm(y: FloatArray, x: FloatArray, offset: FloatArray, alpha: float) -> _Fit:
    """DESeq2 ridge Fisher scoring for the alternating means only (see NOTICE)."""
    # A ridge depends on the coefficient basis. Match DEXSeq's intercept,
    # sample contrasts, exonthis and exonothers:condition1.
    n = len(y) // 2
    design = x.copy()
    design[:, 0] = 1
    design[n:, -1] = x[:n, -1]
    design[:n, -1] = 0
    factors = np.exp(offset)
    beta = np.linalg.lstsq(design, np.log(y / factors + 0.1), rcond=None)[0]
    ridge = np.eye(design.shape[1]) * (1e-3 / np.log(2))
    mu = np.maximum(factors * np.exp(design @ beta), 0.5)
    previous = np.inf
    for _ in range(100):
        root = np.sqrt(mu / (1 + alpha * mu))
        working = np.log(mu / factors) + (y - mu) / mu
        matrix = np.vstack((root[:, None] * design, ridge))
        target = np.concatenate((root * working, np.zeros(len(beta))))
        beta = np.linalg.lstsq(matrix, target, rcond=None)[0]
        if not np.isfinite(beta).all() or np.max(np.abs(beta)) > 30:
            break
        mu = np.maximum(factors * np.exp(design @ beta), 0.5)
        ll = _log_likelihood(y, mu, alpha)
        dev = -2 * ll
        if not np.isfinite(dev):
            break
        if abs(dev - previous) < 1e-8 * (abs(dev) + 0.1):
            return _Fit(beta, mu, ll, True)
        previous = dev
    # Retain the existing unpenalized solver for difficult fits.
    return _fit_glm(y, x, offset, alpha)


def fisher_raw(y, x, offset):
    """Restrict the alternative solver to raw fitting, leaving LRTs unchanged."""
    with patch.object(model, "_fit_glm", _dispersion_glm):
        return _raw_dispersion(y, x, offset)
