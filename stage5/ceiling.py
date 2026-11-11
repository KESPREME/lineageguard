"""Cross-fitted target ceiling in the source feature space.

Pseudo-target labels are used here because this is the ceiling diagnostic.
They are not used to choose a method hyperparameter.
"""

from __future__ import annotations

import hashlib

import numpy as np

from eval.metrics import brier, brier_decomposition
from models.logistic import fit_logistic
from postprocess.intercept import sigmoid


def cluster_fold(block_id: str, n_folds: int, seed: int) -> int:
    digest = hashlib.sha256(f"{seed}|{block_id}".encode("utf-8")).hexdigest()
    return int(digest[:8], 16) % n_folds


def assign_folds(block_ids: np.ndarray, n_folds: int, seed: int) -> np.ndarray:
    return np.array([cluster_fold(str(block), n_folds, seed) for block in block_ids], dtype=int)


def calibration_slope(y: np.ndarray, probability: np.ndarray) -> float | None:
    """Slope from a logistic regression of the label on logit(p). None if it is not finite."""
    y = np.asarray(y, dtype=float)
    probability = np.clip(np.asarray(probability, dtype=float), 1e-6, 1.0 - 1e-6)
    logit = np.log(probability / (1.0 - probability))
    if len(y) < 8 or float(np.std(logit)) < 1e-8 or len(np.unique(y)) < 2:
        return None
    design = np.column_stack([np.ones(len(y)), logit])
    beta = np.array([0.0, 1.0])
    for _ in range(30):
        eta = np.clip(design @ beta, -30, 30)
        mu = 1.0 / (1.0 + np.exp(-eta))
        weight = np.maximum(mu * (1.0 - mu), 1e-8)
        working = eta + (y - mu) / weight
        weighted = design * weight[:, None]
        gram = weighted.T @ design
        try:
            nxt = np.linalg.solve(gram, weighted.T @ working)
        except np.linalg.LinAlgError:
            return None
        if not np.all(np.isfinite(nxt)):
            return None
        if float(np.max(np.abs(nxt - beta))) < 1e-8:
            beta = nxt
            break
        beta = nxt
    slope = float(beta[1])
    return slope if np.isfinite(slope) else None


def _mean_brier_for_C(X: np.ndarray, y: np.ndarray, blocks: np.ndarray, C: float, spec: dict, fit_kwargs: dict) -> float | None:
    seed = int(spec["seed"]) + int(spec["inner_seed_offset"])
    folds = assign_folds(blocks, int(spec["inner_folds"]), seed)
    scores = []
    weights = []
    for fold in range(int(spec["inner_folds"])):
        test = np.flatnonzero(folds == fold)
        train = np.flatnonzero(folds != fold)
        if len(test) == 0 or len(train) == 0 or len(np.unique(y[train])) < 2:
            continue
        beta, intercept = fit_logistic(X[train], y[train], C=float(C), **fit_kwargs)
        probability = sigmoid(intercept + X[test] @ beta)
        scores.append(brier(y[test], probability))
        weights.append(len(test))
    if not weights:
        return None
    return float(np.average(scores, weights=weights))


def choose_ceiling_C(X: np.ndarray, y: np.ndarray, blocks: np.ndarray, spec: dict, fit_kwargs: dict) -> dict:
    """Inner cluster CV. Tie break is the lowest C. This is the ceiling, not a method."""
    chosen = None
    chosen_score = None
    tried = []
    for C in spec["C_grid"]:
        score = _mean_brier_for_C(X, y, blocks, float(C), spec, fit_kwargs)
        tried.append({"C": float(C), "inner_brier": score})
        if score is None:
            continue
        if chosen_score is None or score < chosen_score - 1e-15 or (abs(score - chosen_score) <= 1e-15 and float(C) < chosen):
            chosen = float(C)
            chosen_score = score
    return {"C": chosen, "inner_brier": chosen_score, "tried": tried}


def cross_fit_ceiling(X: np.ndarray, y: np.ndarray, blocks: np.ndarray, spec: dict, fit_kwargs: dict) -> dict:
    folds = assign_folds(blocks, int(spec["outer_folds"]), int(spec["seed"]))
    probability = np.full(len(y), np.nan)
    fold_records = []
    for fold in range(int(spec["outer_folds"])):
        test = np.flatnonzero(folds == fold)
        train = np.flatnonzero(folds != fold)
        record = {"fold": fold, "n_test": int(len(test)), "n_train": int(len(train))}
        if len(test) == 0 or len(train) == 0 or len(np.unique(y[train])) < 2:
            record["status"] = "skipped"
            fold_records.append(record)
            continue
        choice = choose_ceiling_C(X[train], y[train], blocks[train], spec, fit_kwargs)
        record["C"] = choice["C"]
        record["inner_brier"] = choice["inner_brier"]
        if choice["C"] is None:
            record["status"] = "no_C"
            fold_records.append(record)
            continue
        beta, intercept = fit_logistic(X[train], y[train], C=float(choice["C"]), **fit_kwargs)
        probability[test] = sigmoid(intercept + X[test] @ beta)
        record["status"] = "fit"
        fold_records.append(record)
    scored = np.isfinite(probability)
    return {
        "probability": probability,
        "scored_rows": int(scored.sum()),
        "unscored_rows": int((~scored).sum()),
        "folds": fold_records,
    }
