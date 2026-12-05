"""Deterministic Study B arms. The intercept refit is the only use of the support labels, except where an arm says otherwise."""

from __future__ import annotations

import numpy as np

from editors.action_space import ActionSpace
from editors.grid import apply_proposal
from postprocess.intercept import refit_intercept, sigmoid


def predict(X: np.ndarray, beta: np.ndarray, intercept: float) -> np.ndarray:
    return sigmoid(intercept + X @ beta)


def pk_intercept(X_source: np.ndarray, y_source: np.ndarray, X_support: np.ndarray, y_support: np.ndarray, beta: np.ndarray) -> float:
    """Unit-weight intercept on source rows plus the support. The threshold is not moved."""
    offset = np.concatenate([X_source @ beta, X_support @ beta])
    outcome = np.concatenate([y_source, y_support])
    return refit_intercept(offset, outcome)


def ridge_toward(
    X: np.ndarray,
    y: np.ndarray,
    beta_source: np.ndarray,
    beta_start: np.ndarray,
    protected: np.ndarray,
    lam: float,
    *,
    steps: int,
) -> np.ndarray:
    """Newton steps on non-protected coefficients, penalised toward beta_source."""
    free = ~np.asarray(protected, dtype=bool)
    delta = np.asarray(beta_start, dtype=float) - np.asarray(beta_source, dtype=float)
    delta = delta.copy()
    delta[~free] = 0.0
    eye = np.eye(int(free.sum()))
    for _ in range(steps):
        beta = beta_source + delta
        probability = sigmoid(X @ beta)
        weight = probability * (1.0 - probability)
        residual = y - probability
        design = X[:, free]
        gradient = design.T @ residual - 2.0 * lam * delta[free]
        hessian = design.T @ (design * weight[:, None]) + (2.0 * lam) * eye
        step = np.linalg.solve(hessian, gradient)
        delta[free] = delta[free] + step
    beta = beta_source + delta
    beta[~free] = beta_source[~free]
    return beta


def apply_edits(beta, block_ids, protected_blocks, proposal, X_train, point, pack) -> np.ndarray:
    allowed = ActionSpace().by_block(pack)
    return apply_proposal(beta, block_ids, protected_blocks, proposal, X_train, point, allowed)["beta"]
