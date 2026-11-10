from __future__ import annotations

import numpy as np
from sklearn.metrics import average_precision_score, roc_auc_score


def _clip(probability: np.ndarray, eps: float) -> np.ndarray:
    return np.clip(np.asarray(probability, dtype=float), eps, 1.0 - eps)


def brier(y: np.ndarray, probability: np.ndarray) -> float:
    y = np.asarray(y, dtype=float)
    probability = np.asarray(probability, dtype=float)
    return float(np.mean((probability - y) ** 2))


def log_loss(y: np.ndarray, probability: np.ndarray, *, eps: float = 1e-15) -> float:
    y = np.asarray(y, dtype=float)
    probability = _clip(probability, eps)
    return float(-np.mean(y * np.log(probability) + (1 - y) * np.log(1 - probability)))


def auroc(y: np.ndarray, probability: np.ndarray) -> float:
    y = np.asarray(y)
    if len(np.unique(y)) < 2:
        return float("nan")
    return float(roc_auc_score(y, probability))


def pr_auc(y: np.ndarray, probability: np.ndarray) -> float:
    y = np.asarray(y)
    if len(np.unique(y)) < 2:
        return float("nan")
    return float(average_precision_score(y, probability))


def sensitivity_specificity(y: np.ndarray, probability: np.ndarray, threshold: float) -> dict[str, float]:
    y = np.asarray(y).astype(int)
    predicted = np.asarray(probability) >= threshold
    tp = int(np.sum(predicted & (y == 1)))
    fn = int(np.sum(~predicted & (y == 1)))
    tn = int(np.sum(~predicted & (y == 0)))
    fp = int(np.sum(predicted & (y == 0)))
    return {
        "sensitivity": tp / (tp + fn) if (tp + fn) else float("nan"),
        "specificity": tn / (tn + fp) if (tn + fp) else float("nan"),
        "tp": tp,
        "fn": fn,
        "tn": tn,
        "fp": fp,
    }


def brier_decomposition(y: np.ndarray, probability: np.ndarray, *, n_bins: int = 10) -> dict[str, float]:
    """Murphy decomposition. Reliability, resolution, uncertainty.

    Brier = reliability - resolution + uncertainty.
    """
    y = np.asarray(y, dtype=float)
    probability = np.asarray(probability, dtype=float)
    prevalence = float(y.mean())
    uncertainty = prevalence * (1.0 - prevalence)
    # Equal-frequency bins. A constant forecast is one bin.
    order = np.argsort(probability)
    if len(y) == 0:
        return {"reliability": float("nan"), "resolution": float("nan"), "uncertainty": float("nan")}
    bins = np.array_split(order, min(n_bins, len(y)))
    reliability = 0.0
    resolution = 0.0
    for indexes in bins:
        if len(indexes) == 0:
            continue
        weight = len(indexes) / len(y)
        forecast = float(probability[indexes].mean())
        outcome = float(y[indexes].mean())
        reliability += weight * (forecast - outcome) ** 2
        resolution += weight * (outcome - prevalence) ** 2
    return {
        "reliability": float(reliability),
        "resolution": float(resolution),
        "uncertainty": float(uncertainty),
        "calibration_in_the_large": float(probability.mean() - prevalence),
        "brier": brier(y, probability),
    }


def macro_brier(per_lineage: dict[str, float]) -> float:
    if not per_lineage:
        return float("nan")
    return float(np.mean(list(per_lineage.values())))
