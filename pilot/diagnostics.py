"""Fold-L4 source diagnostics. No sealed labels."""

from __future__ import annotations

import numpy as np

from eval.metrics import brier
from postprocess.intercept import refit_intercept, sigmoid


def resistant_gap(X: np.ndarray, y: np.ndarray, lineage: np.ndarray, columns: np.ndarray) -> dict:
    """Fraction of resistant isolates with none of ``columns`` present, by lineage."""
    out = {}
    present = X[:, columns].sum(axis=1) > 0 if columns.size else np.zeros(len(y), dtype=bool)
    for name in sorted(set(lineage.tolist())):
        mask = (lineage == name) & (y == 1)
        n = int(mask.sum())
        if n == 0:
            out[str(name)] = {"resistant": 0, "fraction_without": None}
            continue
        out[str(name)] = {
            "resistant": n,
            "without": int((~present & mask).sum()),
            "fraction_without": float((~present[mask]).mean()),
        }
    return out


def brier_cells(y: np.ndarray, probability: np.ndarray, carries: np.ndarray) -> dict:
    """Brier sums for R/S crossed with carrying a protected feature."""
    y = np.asarray(y, dtype=float)
    probability = np.asarray(probability, dtype=float)
    cells = {}
    for outcome, outcome_mask in (("R", y == 1), ("S", y == 0)):
        for flag, flag_mask in (("protected", carries), ("not_protected", ~carries)):
            mask = outcome_mask & flag_mask
            key = f"{outcome}_{flag}"
            if not np.any(mask):
                cells[key] = {"n": 0, "mean_brier": None, "sum_brier": 0.0}
                continue
            error = (probability[mask] - y[mask]) ** 2
            cells[key] = {
                "n": int(mask.sum()),
                "mean_brier": float(error.mean()),
                "sum_brier": float(error.sum()),
            }
    total = float(np.sum((probability - y) ** 2))
    for cell in cells.values():
        cell["share_of_sum"] = None if total == 0 else float(cell["sum_brier"] / total)
    return {"cells": cells, "sum_brier": total, "n": int(len(y))}


def editable_mass(X: np.ndarray, beta: np.ndarray, editable: np.ndarray) -> dict:
    """Sum of positive and negative linear contributions from non-protected columns."""
    if not np.any(editable):
        return {"positive": 0.0, "negative": 0.0, "n_columns": 0}
    contribution = X[:, editable] * beta[np.asarray(editable)]
    return {
        "positive": float(contribution[contribution > 0].sum()),
        "negative": float(contribution[contribution < 0].sum()),
        "n_columns": int(np.sum(editable)),
        "mean_positive_per_row": float(contribution[contribution > 0].sum() / max(len(X), 1)),
        "mean_negative_per_row": float(contribution[contribution < 0].sum() / max(len(X), 1)),
    }


def murphy(y: np.ndarray, probability: np.ndarray, *, n_bins: int = 10) -> dict:
    """Murphy decomposition of the Brier score, plus calibration-in-the-large.

    Brier = reliability - resolution + uncertainty, with equal-width probability bins.
    """
    y = np.asarray(y, dtype=float)
    probability = np.clip(np.asarray(probability, dtype=float), 0.0, 1.0)
    n = len(y)
    if n == 0:
        return {}
    outcome = float(y.mean())
    bins = np.minimum((probability * n_bins).astype(int), n_bins - 1)
    reliability = 0.0
    resolution = 0.0
    for index in range(n_bins):
        mask = bins == index
        count = int(mask.sum())
        if count == 0:
            continue
        predicted = float(probability[mask].mean())
        observed = float(y[mask].mean())
        reliability += count * (predicted - observed) ** 2
        resolution += count * (observed - outcome) ** 2
    return {
        "n": n,
        "n_bins": n_bins,
        "reliability": reliability / n,
        "resolution": resolution / n,
        "uncertainty": outcome * (1.0 - outcome),
        "brier": float(np.mean((probability - y) ** 2)),
        "calibration_in_the_large": float(probability.mean() - outcome),
    }


def beam_oracle(
    X_train: np.ndarray,
    y_train: np.ndarray,
    X_target: np.ndarray,
    y_target: np.ndarray,
    beta: np.ndarray,
    block_ids: list[str],
    protected: set[str],
    *,
    kappa: float,
    max_edits: int = 5,
    beam_width: int = 50,
    scales: tuple[float, ...] = (0.75, 0.5, 0.0),
    block_scales: dict[str, tuple[float, ...]] | None = None,
) -> dict:
    """Beam search. On a tiny candidate set this is exhaustive. It does not replace the greedy veto."""
    from editors.contract import contribution_change

    groups: dict[str, np.ndarray] = {}
    for index, name in enumerate(block_ids):
        groups.setdefault(name, []).append(index)
    groups = {name: np.asarray(indexes, dtype=int) for name, indexes in groups.items()}
    if block_scales is None:
        options = {block: scales for block in groups if block not in protected}
    else:
        options = {
            block: tuple(scale for scale in allowed if scale != 1.0)
            for block, allowed in block_scales.items()
            if any(scale != 1.0 for scale in allowed)
        }
    beta = np.asarray(beta, dtype=float)
    unedited_intercept = refit_intercept(X_train @ beta, y_train)
    unedited = brier(y_target, sigmoid(unedited_intercept + X_target @ beta))

    def score(chosen: dict[str, float]) -> float | None:
        trial = beta.copy()
        for block, scale in chosen.items():
            trial[groups[block]] = scale * beta[groups[block]]
        if contribution_change(X_train, beta, trial) > kappa + 1e-9:
            return None
        intercept = refit_intercept(X_train @ trial, y_train)
        return brier(y_target, sigmoid(intercept + X_target @ trial))

    # Each state is (brier, tuple of (block, scale) sorted).
    beam = [(unedited, tuple())]
    best = {0: 0.0}
    for _depth in range(max_edits):
        expanded = []
        for current, chosen in beam:
            used = {block for block, _scale in chosen}
            for block, block_scales_ in options.items():
                if block in used:
                    continue
                for scale in block_scales_:
                    trial_chosen = dict(chosen)
                    trial_chosen[block] = float(scale)
                    value = score(trial_chosen)
                    if value is None:
                        continue
                    expanded.append((value, tuple(sorted(trial_chosen.items()))))
        if not expanded:
            break
        expanded.sort(key=lambda item: (item[0], item[1]))
        # Unique states, best score first, capped at the beam width.
        deduped = []
        seen = set()
        for value, chosen in expanded:
            if chosen in seen:
                continue
            seen.add(chosen)
            deduped.append((value, chosen))
            if len(deduped) >= beam_width:
                break
        beam = deduped
        for value, chosen in beam:
            delta = float(unedited - value)
            best[len(chosen)] = max(best.get(len(chosen), 0.0), delta)
    return {
        "kappa": kappa,
        "max_edits": max_edits,
        "beam_width": beam_width,
        "exhaustive": len(options) <= 6 and max_edits <= 2,
        "delta_by_edits": {str(edits): best[edits] for edits in sorted(best)},
        "best_delta": float(max(best.values()) if best else 0.0),
    }


def oracle_path(
    X_train: np.ndarray,
    y_train: np.ndarray,
    X_target: np.ndarray,
    y_target: np.ndarray,
    beta: np.ndarray,
    block_ids: list[str],
    protected: set[str],
    *,
    kappa: float,
    max_edits: int,
    scales: tuple[float, ...] = (0.75, 0.5, 0.0),
    block_scales: dict[str, tuple[float, ...]] | None = None,
) -> dict:
    """Greedy edits. The identity (zero edits) is the start, so the reported gain is ≥ 0.

    Scores at B = 5, 10 and 20 are the gain after that many accepted edits, or the
    gain when the search stops if it stops sooner.
    """
    from editors.contract import contribution_change

    groups: dict[str, np.ndarray] = {}
    for index, name in enumerate(block_ids):
        groups.setdefault(name, []).append(index)
    groups = {name: np.asarray(indexes, dtype=int) for name, indexes in groups.items()}
    if block_scales is None:
        candidates = [block for block in groups if block not in protected]
        scale_of = {block: scales for block in candidates}
    else:
        candidates = [block for block, allowed in block_scales.items() if any(scale != 1.0 for scale in allowed)]
        scale_of = {
            block: tuple(scale for scale in block_scales[block] if scale != 1.0) for block in candidates
        }
    chosen: dict[str, float] = {}
    beta = np.asarray(beta, dtype=float)
    unedited_intercept = refit_intercept(X_train @ beta, y_train)
    unedited = brier(y_target, sigmoid(unedited_intercept + X_target @ beta))
    best = unedited
    steps = [{"edits": 0, "brier": unedited, "delta_brier": 0.0, "block": None, "scale": 1.0}]
    for _ in range(max_edits):
        step_best = None
        for block in candidates:
            if block in chosen:
                continue
            for scale in scale_of[block]:
                trial = beta.copy()
                for done, done_scale in chosen.items():
                    trial[groups[done]] = done_scale * beta[groups[done]]
                trial[groups[block]] = scale * beta[groups[block]]
                if contribution_change(X_train, beta, trial) > kappa + 1e-9:
                    continue
                intercept = refit_intercept(X_train @ trial, y_train)
                score = brier(y_target, sigmoid(intercept + X_target @ trial))
                if step_best is None or score < step_best[0] - 1e-15:
                    step_best = (score, block, scale)
        if step_best is None or step_best[0] >= best - 1e-15:
            break
        chosen[step_best[1]] = step_best[2]
        best = step_best[0]
        steps.append(
            {
                "edits": len(chosen),
                "brier": best,
                "delta_brier": float(unedited - best),
                "block": step_best[1],
                "scale": step_best[2],
            }
        )
    capped = {}
    for budget in (5, 10, 20):
        reached = [step for step in steps if step["edits"] <= budget]
        last = reached[-1]
        capped[str(budget)] = {
            "edits_used": last["edits"],
            "delta_brier": last["delta_brier"],
            "brier": last["brier"],
        }
    return {
        "kappa": kappa,
        "unedited_brier": unedited,
        "identity_included": True,
        "min_delta_brier": float(min(step["delta_brier"] for step in steps)),
        "at_budget": capped,
        "steps": steps,
    }
