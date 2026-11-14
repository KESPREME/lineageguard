"""Firth logistic regression.

The penalty is Jeffreys' prior (Firth 1993, Biometrika 80:27-38). This is the
fallback and the second FC4 model. No causal or clinical claim is made.
"""

from __future__ import annotations

import numpy as np
from scipy.stats import norm


def firth_logit(x: np.ndarray, y: np.ndarray, max_iter: int = 100, tol: float = 1e-8) -> dict:
    """Return coefficients, standard errors, and whether the iteration converged.

    `x` includes the intercept column. `y` is binary.
    """
    design = np.asarray(x, dtype=float)
    outcome = np.asarray(y, dtype=float)
    if design.ndim != 2 or design.shape[0] != outcome.shape[0]:
        raise ValueError("design and outcome lengths differ")
    beta = np.zeros(design.shape[1], dtype=float)
    cov = np.eye(design.shape[1])
    converged = False
    for _ in range(max_iter):
        eta = np.clip(design @ beta, -20, 20)
        pi = 1.0 / (1.0 + np.exp(-eta))
        weight = pi * (1.0 - pi)
        weighted = design * weight[:, None]
        info = design.T @ weighted
        cov = np.linalg.pinv(info)
        hat = np.sum((design @ cov) * weighted, axis=1)
        score = design.T @ (outcome - pi + hat * (0.5 - pi))
        delta = cov @ score
        beta = beta + delta
        if float(np.max(np.abs(delta))) < tol:
            converged = True
            break
    se = np.sqrt(np.clip(np.diag(cov), 0, None))
    return {"beta": beta, "se": se, "converged": converged, "cov": cov}


def one_sided_p(beta: float, se: float) -> float:
    """One-sided p for a positive coefficient, from the Wald statistic."""
    if not np.isfinite(beta) or not np.isfinite(se):
        return float("nan")
    if se <= 0:
        return 0.0 if beta > 0 else 1.0
    return float(1.0 - norm.cdf(beta / se))
