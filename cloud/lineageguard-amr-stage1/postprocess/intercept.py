from __future__ import annotations

import numpy as np
from scipy.optimize import brentq


def sigmoid(z: np.ndarray | float) -> np.ndarray:
    z = np.clip(np.asarray(z, dtype=float), -30, 30)
    return 1.0 / (1.0 + np.exp(-z))


def refit_intercept(offset: np.ndarray, y: np.ndarray) -> float:
    """Source-only intercept MLE with coefficients held as an offset.

    Solves sum_i (y_i - sigmoid(b0 + offset_i)) = 0, so the mean predicted
    probability equals the source prevalence.
    """
    offset = np.asarray(offset, dtype=float)
    y = np.asarray(y, dtype=float)
    prevalence = float(y.mean())
    if prevalence <= 0:
        return -30.0
    if prevalence >= 1:
        return 30.0

    def score(intercept: float) -> float:
        return float(np.sum(y - sigmoid(intercept + offset)))

    low, high = -30.0, 30.0
    # The score is strictly decreasing. Expand if the root is outside.
    for _ in range(4):
        if score(low) > 0 and score(high) < 0:
            break
        low, high = low - 20, high + 20
    return float(brentq(score, low, high, xtol=1e-12))


def mean_logit_correction(
    intercept: float,
    beta: np.ndarray,
    beta_edited: np.ndarray,
    x_mean: np.ndarray,
) -> float:
    """Preserve the source mean logit. Not the primary correction.

    This does not restore the mean predicted probability, because the
    logistic function is nonlinear.
    """
    return float(intercept + np.sum((beta - beta_edited) * x_mean))


def fit_platt(decision: np.ndarray, y: np.ndarray) -> tuple[float, float]:
    """Intercept and slope on a decision value. Returns (intercept, slope)."""
    from sklearn.linear_model import LogisticRegression

    decision = np.asarray(decision, dtype=float).reshape(-1, 1)
    y = np.asarray(y)
    if len(np.unique(y)) < 2:
        return 0.0, 1.0
    clf = LogisticRegression(C=np.inf, solver="lbfgs", max_iter=200)
    clf.fit(decision, y)
    return float(clf.intercept_[0]), float(clf.coef_.ravel()[0])
