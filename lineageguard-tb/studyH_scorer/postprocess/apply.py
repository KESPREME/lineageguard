from __future__ import annotations

import numpy as np

from postprocess.intercept import fit_platt, mean_logit_correction, refit_intercept, sigmoid
from postprocess.threshold import operating_threshold


def apply_p(
    X: np.ndarray,
    y: np.ndarray,
    beta: np.ndarray,
    *,
    mode: str = "source_intercept_mle",
    original_intercept: float = 0.0,
    original_beta: np.ndarray | None = None,
    platt_decision: np.ndarray | None = None,
    platt_y: np.ndarray | None = None,
    inner_probability: np.ndarray | None = None,
    inner_y: np.ndarray | None = None,
    specificity_target: float = 0.98,
) -> dict:
    """Shared post-processing. Arms must not recalibrate themselves.

    ``mode`` is ``source_intercept_mle`` (primary), ``mean_logit``, or ``platt``.
    The threshold is chosen on inner out-of-fold probabilities when those are
    supplied, and is otherwise chosen on the same source rows (a development
    fallback that the pilot flags).
    """
    X = np.asarray(X, dtype=float)
    y = np.asarray(y)
    beta = np.asarray(beta, dtype=float)
    offset = X @ beta
    if mode == "source_intercept_mle":
        intercept = refit_intercept(offset, y)
        probability = sigmoid(intercept + offset)
    elif mode == "mean_logit":
        if original_beta is None:
            raise ValueError("mean_logit correction needs the unedited coefficients.")
        intercept = mean_logit_correction(original_intercept, original_beta, beta, X.mean(axis=0))
        probability = sigmoid(intercept + offset)
    elif mode == "platt":
        if platt_decision is None or platt_y is None:
            raise ValueError("Platt scaling needs inner out-of-fold decision values.")
        intercept, slope = fit_platt(platt_decision, platt_y)
        probability = sigmoid(intercept + slope * offset)
    else:
        raise ValueError(f"Unknown post-processing mode: {mode}")
    slope_out = float(slope) if mode == "platt" else 1.0
    threshold_probability = inner_probability if inner_probability is not None else probability
    threshold_y = inner_y if inner_y is not None else y
    threshold = operating_threshold(threshold_y, threshold_probability, target_specificity=specificity_target)
    return {
        "mode": mode,
        "intercept": float(intercept),
        "slope": slope_out,
        "probability": np.asarray(probability, dtype=float),
        "threshold": threshold,
        "mean_probability": float(np.mean(probability)),
        "prevalence": float(np.mean(y)),
    }
