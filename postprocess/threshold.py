from __future__ import annotations

import numpy as np


def operating_threshold(y: np.ndarray, probability: np.ndarray, *, target_specificity: float = 0.98) -> dict:
    """Highest-sensitivity threshold whose specificity is at least the target.

    Predictions are resistant when probability >= threshold. If no threshold
    meets the target, the threshold with specificity closest to the target is
    returned and ``target_met`` is false.
    """
    y = np.asarray(y).astype(int)
    probability = np.asarray(probability, dtype=float)
    candidates = np.unique(probability)
    extra = []
    if len(candidates):
        extra = [float(candidates.min()) - 1e-6, float(candidates.max()) + 1e-6]
    else:
        extra = [0.5]
    thresholds = sorted(set([float(value) for value in candidates] + extra))
    records = []
    n_neg = int(np.sum(y == 0))
    n_pos = int(np.sum(y == 1))
    for threshold in thresholds:
        predicted = probability >= threshold
        tp = int(np.sum(predicted & (y == 1)))
        tn = int(np.sum(~predicted & (y == 0)))
        sensitivity = tp / n_pos if n_pos else float("nan")
        specificity = tn / n_neg if n_neg else float("nan")
        records.append((threshold, sensitivity, specificity))
    meeting = [row for row in records if row[2] == row[2] and row[2] + 1e-12 >= target_specificity]
    if meeting:
        # Max sensitivity, then the lower threshold (more resistant calls) on ties.
        chosen = sorted(meeting, key=lambda row: (row[1], -row[0]), reverse=True)[0]
        return {
            "threshold": chosen[0],
            "sensitivity": chosen[1],
            "specificity": chosen[2],
            "target_specificity": target_specificity,
            "target_met": True,
        }
    finite = [row for row in records if row[2] == row[2]]
    chosen = min(finite, key=lambda row: abs(row[2] - target_specificity))
    return {
        "threshold": chosen[0],
        "sensitivity": chosen[1],
        "specificity": chosen[2],
        "target_specificity": target_specificity,
        "target_met": False,
    }
