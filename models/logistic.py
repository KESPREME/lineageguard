from __future__ import annotations

import warnings

import numpy as np
from sklearn.linear_model import LogisticRegression


def fit_logistic(
    X: np.ndarray,
    y: np.ndarray,
    *,
    C: float = 1.0,
    l1_ratio: float = 0.5,
    max_iter: int = 200,
    tol: float = 1e-3,
    seed: int = 20261110,
) -> tuple[np.ndarray, float]:
    """Elastic-net logistic regression on unscaled binary columns.

    ``l1_ratio`` 0 is ridge and 1 is lasso. Coefficients are log-odds per
    presence of a feature, conditional on the other columns and the penalty.
    They are not biological effects.
    """
    if X.ndim != 2:
        raise ValueError("X must be a 2-d matrix.")
    if len(np.unique(y)) < 2:
        # No outcome variation: a zero coefficient vector and an intercept at
        # the observed prevalence (logit). This is a fit, not an imputed label.
        prevalence = float(np.mean(y))
        prevalence = min(max(prevalence, 1e-6), 1 - 1e-6)
        intercept = float(np.log(prevalence / (1 - prevalence)))
        return np.zeros(X.shape[1], dtype=float), intercept
    clf = LogisticRegression(
        solver="saga",
        l1_ratio=l1_ratio,
        C=C,
        max_iter=max_iter,
        tol=tol,
        random_state=seed,
        fit_intercept=True,
    )
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message=".*penalty.*deprecated.*")
        clf.fit(X, y)
    return clf.coef_.ravel().astype(float), float(clf.intercept_[0])


def linear_predictor(X: np.ndarray, beta: np.ndarray, intercept: float) -> np.ndarray:
    return intercept + X @ beta
