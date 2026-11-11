"""Classification floors for protected carriers. Used by KEB, HTM, and LFR."""

from __future__ import annotations

import numpy as np

from postprocess.intercept import sigmoid


def logit(probability: float) -> float:
    probability = min(max(float(probability), 1e-6), 1.0 - 1e-6)
    return float(np.log(probability / (1.0 - probability)))


def lone_carrier_floor(intercept: float, threshold: float) -> float:
    """Smallest coefficient that keeps a lone carrier at the source-locked threshold."""
    return logit(threshold) - float(intercept)


def apply_protected_floor(beta: np.ndarray, protected: np.ndarray, floor: float) -> np.ndarray:
    """Keep each protected sign. Non-negative protected coefficients stay at or above max(floor, 0)."""
    out = np.asarray(beta, dtype=float).copy()
    lower = max(float(floor), 0.0)
    for index in np.flatnonzero(protected):
        value = out[index]
        if value >= -1e-15:
            out[index] = max(value, lower)
        else:
            out[index] = min(value, -1e-15)
    return out


def lone_carrier_probability(intercept: float, coefficient: float) -> float:
    return float(sigmoid(intercept + coefficient))


def classification_preserving_floor(
    probability: np.ndarray,
    probability_b0: np.ndarray,
    *,
    threshold: float,
    group12_carrier: np.ndarray,
) -> np.ndarray:
    """Group 1/2 carriers with p_B0 >= t keep p >= t. Other rows are unchanged."""
    out = np.asarray(probability, dtype=float).copy()
    hold = np.asarray(group12_carrier, dtype=bool) & (np.asarray(probability_b0) >= threshold) & (out < threshold)
    out[hold] = threshold
    return out
