"""Sign-safe expanded edits. Protected coefficients and the intercept stay put.

E-SSX hyperparameter selection does not take pseudo-target labels.
The oracle and the final score do.
"""

from __future__ import annotations

from collections import defaultdict

import numpy as np

from eval.metrics import brier
from postprocess.intercept import refit_intercept, sigmoid

ATTENUATION = (0.5, 0.75)
UPWEIGHT = (1.25, 1.5, 2.0)
ADDITIVE = (0.25, 0.5, 1.0)


def block_index(block_ids: list[str]) -> dict[str, np.ndarray]:
    groups: dict[str, list[int]] = defaultdict(list)
    for index, block in enumerate(block_ids):
        groups[str(block)].append(index)
    return {block: np.asarray(indexes, dtype=int) for block, indexes in groups.items()}


def eligible_blocks(features, drug: str, genes: dict, consequences: set[str], excluded_grades: set[str]) -> list[str]:
    """A block is eligible only when every member passes the frozen gene, consequence, and grade rule."""
    allowed_genes = set(genes[drug])
    by_block: dict[str, list] = defaultdict(list)
    for row in features.itertuples(index=False):
        by_block[str(row.block_id)].append(row)
    kept = []
    for block, rows in by_block.items():
        if any(bool(row.protected) for row in rows):
            continue
        gene_ok = all(str(row.gene) in allowed_genes for row in rows)
        consequence_ok = all(str(row.consequence) in consequences for row in rows)
        grade_ok = all(str(row.grade_after_rules) not in excluded_grades for row in rows)
        if gene_ok and consequence_ok and grade_ok:
            kept.append(block)
    return sorted(kept)


def apply_action(beta: np.ndarray, columns: np.ndarray, kind: str, value: float) -> np.ndarray:
    """Return a new coefficient vector. The intercept is not part of this vector."""
    out = np.asarray(beta, dtype=float).copy()
    current = out[columns]
    if kind == "scale":
        out[columns] = current * float(value)
    elif kind == "add":
        if np.any(current < -1e-15):
            raise ValueError("An additive move on a negative coefficient is not allowed.")
        out[columns] = current + float(value)
    else:
        raise ValueError(kind)
    return out


def sign_safe(beta: np.ndarray, beta_new: np.ndarray, columns: np.ndarray, kind: str, value: float) -> bool:
    before = beta[columns]
    after = beta_new[columns]
    if kind == "add":
        if float(value) <= 0 or np.any(before < -1e-15):
            return False
    for old, new in zip(before, after):
        if abs(old) <= 1e-15:
            if kind == "add" and new <= 0:
                return False
            if kind == "scale" and abs(new) > 1e-15:
                return False
            continue
        if np.sign(old) != np.sign(new) or abs(new) <= 1e-15:
            return False
    return True


def kappa_of(X: np.ndarray, beta: np.ndarray, beta_new: np.ndarray) -> float:
    return float(abs(np.mean(X @ (beta_new - beta))))


def predict(X_train, y_train, X_score, beta) -> np.ndarray:
    intercept = refit_intercept(X_train @ beta, y_train)
    return sigmoid(intercept + X_score @ beta), float(intercept)


def legal_actions(beta: np.ndarray, groups: dict[str, np.ndarray], eligible: set[str], protected: set[str], used: set[str]) -> list[tuple]:
    actions = []
    for block, columns in groups.items():
        if block in used or block in protected:
            continue
        current = beta[columns]
        actions.append((block, "scale", 0.5))
        actions.append((block, "scale", 0.75))
        if block not in eligible:
            continue
        if np.any(current < -1e-15):
            continue
        actions.append((block, "add", 0.25))
        actions.append((block, "add", 0.5))
        actions.append((block, "add", 1.0))
        if np.any(current > 1e-15):
            actions.append((block, "scale", 1.25))
            actions.append((block, "scale", 1.5))
            actions.append((block, "scale", 2.0))
    return actions


def _accepts(origin, current, groups, X_source, block, kind, value, kappa_max) -> np.ndarray | None:
    columns = groups[block]
    trial = apply_action(current, columns, kind, value)
    if not sign_safe(current, trial, columns, kind, value):
        return None
    if kappa_of(X_source, origin, trial) > kappa_max + 1e-12:
        return None
    return trial


def greedy_oracle(X_source, y_source, X_target, y_target, beta, groups, eligible, protected, *, budget: int, kappa_max: float) -> dict:
    """Greedy forward on the pseudo-target. P is refit on the source after every candidate."""
    current = np.asarray(beta, dtype=float).copy()
    used: set[str] = set()
    steps = []
    base_p, _ = predict(X_source, y_source, X_target, current)
    base = brier(y_target, base_p)
    best_brier = base
    while len(steps) < budget:
        best = None
        for block, kind, value in legal_actions(current, groups, eligible, protected, used):
            trial = _accepts(beta, current, groups, X_source, block, kind, value, kappa_max)
            if trial is None:
                continue
            probability, _ = predict(X_source, y_source, X_target, trial)
            score = brier(y_target, probability)
            if best is None or score < best[0] - 1e-15:
                best = (score, block, kind, value, trial)
        if best is None or best[0] >= best_brier - 1e-15:
            break
        _, block, kind, value, trial = best
        current = trial
        used.add(block)
        best_brier = best[0]
        steps.append({"block_id": block, "action": kind, "value": value, "target_brier": best_brier, "edits": len(used)})
    return {
        "steps": steps,
        "n_edits": len(steps),
        "b0_brier": base,
        "brier": best_brier,
        "gain": base - best_brier,
        "beta": current,
        "kappa": kappa_of(X_source, beta, current),
    }


def rank_blocks(beta: np.ndarray, groups: dict[str, np.ndarray], eligible: list[str], resistant_counts: dict[str, int]) -> list[str]:
    ranked = []
    for block in eligible:
        columns = groups[block]
        if np.any(beta[columns] < -1e-15):
            continue
        ranked.append(block)
    ranked.sort(key=lambda block: (-int(resistant_counts.get(block, 0)), block))
    return ranked


def edit_from_rule(beta, groups, ranked: list[str], X_source, *, B: int, a: float, upweight: float, kappa_max: float) -> np.ndarray:
    current = np.asarray(beta, dtype=float).copy()
    used = 0
    for block in ranked:
        if used >= B:
            break
        columns = groups[block]
        kind = "scale" if np.any(current[columns] > 1e-15) else "add"
        value = upweight if kind == "scale" else a
        trial = _accepts(beta, current, groups, X_source, block, kind, value, kappa_max)
        if trial is None:
            continue
        current = trial
        used += 1
    return current


def select_e_ssx(X, y, lineage, beta, groups, ranked, *, grid_B, grid_a, upweight, kappa_max) -> dict:
    """Choose B and a from source lineages only. There is no pseudo-target argument."""
    scores = []
    lineages = sorted(set(np.asarray(lineage).tolist()))
    for B in grid_B:
        for a in grid_a:
            fold_scores = []
            weights = []
            for name in lineages:
                val = np.flatnonzero(lineage == name)
                train = np.flatnonzero(lineage != name)
                if len(val) == 0 or len(train) == 0 or len(np.unique(y[train])) < 2 or len(np.unique(y[val])) < 2:
                    continue
                edited = edit_from_rule(beta, groups, ranked, X[train], B=int(B), a=float(a), upweight=upweight, kappa_max=kappa_max)
                probability, _ = predict(X[train], y[train], X[val], edited)
                fold_scores.append(brier(y[val], probability))
                weights.append(len(val))
            if not weights:
                mean = None
            else:
                mean = float(np.average(fold_scores, weights=weights))
            scores.append({"B": int(B), "a": float(a), "mean_brier": mean})
    valid = [row for row in scores if row["mean_brier"] is not None]
    if not valid:
        chosen = {"B": int(grid_B[0]), "a": float(grid_a[0]), "mean_brier": None, "fallback": "first_grid_point"}
    else:
        valid.sort(key=lambda row: (row["mean_brier"], row["B"], row["a"]))
        chosen = valid[0]
    return {"chosen": chosen, "grid": scores}
