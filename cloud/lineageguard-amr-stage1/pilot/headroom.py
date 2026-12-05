"""Section 12 statistics on a source fold's pseudo-target. No sealed labels."""

from __future__ import annotations

from pathlib import Path

import numpy as np

from core.paths import assert_development_path
from eval.metrics import brier
from postprocess.intercept import refit_intercept, sigmoid


def _edited(beta: np.ndarray, block_ids: list[str], block: str, scale: float) -> np.ndarray:
    trial = beta.copy()
    indexes = [index for index, name in enumerate(block_ids) if name == block]
    trial[indexes] = scale * beta[indexes]
    return trial


def oracle_delta(
    X_train: np.ndarray,
    y_train: np.ndarray,
    X_target: np.ndarray,
    y_target: np.ndarray,
    beta: np.ndarray,
    block_ids: list[str],
    protected_blocks: set[str],
    *,
    scales: tuple[float, ...] = (0.75, 0.5, 0.0),
    budget_b: int = 10,
    kappa: float = 0.25,
) -> float:
    """Greedy attenuation headroom on a pseudo-target.

    Pseudo-target labels are used only to score candidate edits. The intercept
    is fit on the training rows. This is an upper reference for an editor, and
    a lower bound on a true oracle search.
    """
    from editors.contract import contribution_change

    groups: dict[str, np.ndarray] = {}
    for index, name in enumerate(block_ids):
        groups.setdefault(name, []).append(index)
    groups = {name: np.asarray(indexes, dtype=int) for name, indexes in groups.items()}
    candidates = sorted(block for block in groups if block not in protected_blocks)
    chosen: dict[str, float] = {}

    def materialise() -> np.ndarray:
        trial = np.array(beta, dtype=float, copy=True)
        for block, scale in chosen.items():
            trial[groups[block]] = scale * beta[groups[block]]
        return trial

    unedited_intercept = refit_intercept(X_train @ beta, y_train)
    unedited = brier(y_target, sigmoid(unedited_intercept + X_target @ beta))
    best_score = unedited
    for _ in range(budget_b):
        step_best = None
        for block in candidates:
            if block in chosen:
                continue
            for scale in scales:
                chosen[block] = scale
                trial = materialise()
                del chosen[block]
                if contribution_change(X_train, beta, trial) > kappa + 1e-9:
                    continue
                intercept = refit_intercept(X_train @ trial, y_train)
                score = brier(y_target, sigmoid(intercept + X_target @ trial))
                if step_best is None or score < step_best[0] - 1e-15:
                    step_best = (score, block, scale)
        if step_best is None or step_best[0] >= best_score - 1e-15:
            break
        chosen[step_best[1]] = step_best[2]
        best_score = step_best[0]
    return float(unedited - best_score)


def _scale_of(current: np.ndarray, original: np.ndarray, block_ids: list[str], block: str) -> float:
    indexes = [index for index, name in enumerate(block_ids) if name == block]
    if not indexes:
        return 1.0
    original_value = original[indexes[0]]
    if original_value == 0:
        return 1.0
    return float(current[indexes[0]] / original_value)


def unexplained_resistance(X: np.ndarray, y: np.ndarray, protected_columns: np.ndarray) -> float:
    resistant = y == 1
    if not resistant.any():
        return float("nan")
    if protected_columns.size == 0:
        return 1.0
    covered = X[np.ix_(resistant, protected_columns)].sum(axis=1) > 0
    return float(1.0 - covered.mean())


def assert_source_only(path: Path | None) -> None:
    if path is not None:
        assert_development_path(path)
