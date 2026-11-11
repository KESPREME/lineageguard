"""Study D aggregates. No sealed path and no per-isolate output."""

from __future__ import annotations

import numpy as np
from sklearn.model_selection import StratifiedKFold

from eval.metrics import brier
from postprocess.intercept import refit_intercept, sigmoid

MULTIPLIERS = (0.5, 0.75, 1.25, 1.5)
ATTENUATE = (0.5, 0.75)


def ece(y: np.ndarray, probability: np.ndarray, *, n_bins: int = 10) -> float:
    y = np.asarray(y, dtype=float)
    probability = np.clip(np.asarray(probability, dtype=float), 0.0, 1.0)
    if len(y) == 0:
        return float("nan")
    edges = np.linspace(0.0, 1.0, n_bins + 1)
    total = 0.0
    for index in range(n_bins):
        if index == n_bins - 1:
            mask = (probability >= edges[index]) & (probability <= edges[index + 1])
        else:
            mask = (probability >= edges[index]) & (probability < edges[index + 1])
        if not np.any(mask):
            continue
        total += float(mask.mean()) * abs(float(y[mask].mean()) - float(probability[mask].mean()))
    return float(total)


def sample_k(y: np.ndarray, k: int, rng: np.random.Generator, *, attempts: int = 1000) -> np.ndarray:
    y = np.asarray(y, dtype=int)
    if k > len(y):
        raise ValueError("k is larger than the target lineage.")
    for _ in range(attempts):
        chosen = rng.choice(len(y), size=k, replace=False)
        resistant = int(y[chosen].sum())
        if resistant >= 2 and k - resistant >= 2:
            return np.sort(chosen.astype(int))
    raise RuntimeError("No k draw had two resistant and two susceptible isolates.")


def cv_folds(y: np.ndarray, *, cap: int, seed: int) -> list[tuple[np.ndarray, np.ndarray]] | None:
    y = np.asarray(y, dtype=int)
    minority = int(min(y.sum(), len(y) - y.sum()))
    splits = min(cap, minority)
    if splits < 2:
        return None
    folder = StratifiedKFold(n_splits=splits, shuffle=True, random_state=seed)
    return [(train, test) for train, test in folder.split(np.zeros(len(y)), y)]


def predict_with_intercept(X_fit: np.ndarray, y_fit: np.ndarray, X_out: np.ndarray, beta: np.ndarray) -> np.ndarray:
    intercept = refit_intercept(X_fit @ beta, y_fit)
    return sigmoid(intercept + X_out @ beta)


def museamr_frozen_head(
    X_k: np.ndarray,
    y_k: np.ndarray,
    X_out: np.ndarray,
    beta: np.ndarray,
) -> np.ndarray:
    """Freeze the source coefficients and refit only the intercept on the same k labels.

    This is the feasible piece of Liu et al., MuseAMR (medRxiv, 22 July 2026,
    doi:10.64898/2026.07.20.26358475): their fine-tune leaves the backbone frozen
    and the classifier trainable. It is not their network, not a 10% or 50%
    regional draw, and not a 1:5 resistant-to-susceptible episode. Those would
    use a different label set than this k.
    """
    return predict_with_intercept(X_k, y_k, X_out, beta)


def cv_brier_ece(
    beta: np.ndarray,
    X_k: np.ndarray,
    y_k: np.ndarray,
    folds: list[tuple[np.ndarray, np.ndarray]],
) -> tuple[float, float]:
    briers = []
    eces = []
    for train, test in folds:
        if len(np.unique(y_k[train])) < 2:
            probability = np.full(len(test), float(np.mean(y_k[train])))
        else:
            probability = predict_with_intercept(X_k[train], y_k[train], X_k[test], beta)
        briers.append(brier(y_k[test], probability))
        eces.append(ece(y_k[test], probability))
    return float(np.mean(briers)), float(np.mean(eces))


def choose_candidate(rows: list[dict]) -> dict:
    """Strictly better inner-CV Brier and ECE no worse than no-edit. Else no-edit."""
    anchor = next(row for row in rows if row["name"] == "no_edit")
    legal = [
        row
        for row in rows
        if row["name"] != "no_edit"
        and row["brier"] < anchor["brier"] - 1e-15
        and row["ece"] <= anchor["ece"] + 1e-15
    ]
    if not legal:
        return anchor
    legal.sort(key=lambda row: (row["brier"], row["n_edits"], row["name"]))
    return legal[0]


def bootstrap_intervals(values: list[float], *, n_replicates: int = 2000, seed: int = 20261110) -> dict:
    array = np.asarray(values, dtype=float)
    rng = np.random.default_rng(seed)
    draws = rng.choice(array, size=(n_replicates, len(array)), replace=True).mean(axis=1)
    return {
        "mean": float(array.mean()),
        "ci95": [float(np.quantile(draws, 0.025)), float(np.quantile(draws, 0.975))],
        "ci90": [float(np.quantile(draws, 0.05)), float(np.quantile(draws, 0.95))],
        "n": int(len(array)),
    }


def clears_bar(summary: dict, *, delta: float = 0.005) -> bool:
    low, _high = summary["ci95"]
    return bool(summary["mean"] >= delta and low > 0.0)


def tost_equivalent(summary: dict, *, delta: float = 0.005) -> bool:
    low, high = summary["ci90"]
    return bool(low > -delta and high < delta)


def apply_block_multipliers(
    beta: np.ndarray,
    block_ids: list[str],
    edits: list[dict],
    *,
    protected: set[str],
    ahpc: set[str],
    grade45: set[str],
) -> tuple[np.ndarray, list[dict], list[dict]]:
    """Multiply whole blocks. Protected and ahpC stay put. Grade 4/5 are not up-weighted."""
    groups: dict[str, list[int]] = {}
    for index, block in enumerate(block_ids):
        groups.setdefault(str(block), []).append(index)
    updated = np.asarray(beta, dtype=float).copy()
    accepted = []
    rejected = []
    for edit in edits:
        block = str(edit["block_id"])
        multiplier = float(edit["multiplier"])
        reason = None
        if block not in groups:
            reason = "unknown_block"
        elif block in protected or block in ahpc:
            reason = "protected"
        elif multiplier not in MULTIPLIERS:
            reason = "multiplier"
        elif block in grade45 and multiplier not in ATTENUATE:
            reason = "grade_4_5_upweight"
        else:
            columns = groups[block]
            trial = updated.copy()
            trial[columns] *= multiplier
            if np.any(np.sign(trial[columns]) * np.sign(updated[columns]) < 0):
                reason = "sign"
            else:
                updated = trial
                accepted.append({"block_id": block, "multiplier": multiplier})
        if reason:
            rejected.append({"block_id": block, "reason": reason})
    return updated, accepted, rejected
