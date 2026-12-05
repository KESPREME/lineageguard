"""Editor grids with an identity point, and the inner-fold argmin.

Thresholds and multipliers are the levels named in the Stage 1 configuration.
Budgets and kappa are the protocol set. The identity point is a legal
selection: it is the unedited coefficient vector.
"""

from __future__ import annotations

import numpy as np

from editors.action_space import ActionSpace
from editors.contract import validate_and_apply
from editors.deterministic import propose_e1, propose_e2, propose_e3
from editors.random_edit import random_edits
from eval.metrics import brier
from postprocess.apply import apply_p
from postprocess.intercept import sigmoid

BUDGETS = (5, 10, 20)
KAPPAS = (0.1, 0.25, 0.5)
THRESHOLDS = (2, 3)
MULTIPLIERS = (0.5, 0.0)


def identity_point() -> dict:
    return {
        "name": "identity",
        "identity": True,
        "B": None,
        "kappa": None,
        "threshold": None,
        "multiplier": 1.0,
        "group3_threshold": None,
        "group3_multiplier": None,
    }


def _e3_point(**fields) -> dict:
    point = {
        "identity": False,
        "threshold": None,
        "multiplier": None,
        "group3_threshold": None,
        "group3_multiplier": None,
    }
    point.update(fields)
    return point


def e3_grid() -> list[dict]:
    """Identity, then the Group 4/5 grid, then the Group 3/unlisted branch.

    The branch uses the same annotation points at threshold + 1 and multipliers
    {0.75, 0.5}. Budgets and kappa are not extended.
    """
    points = [identity_point()]
    for budget in BUDGETS:
        for kappa in KAPPAS:
            for threshold in THRESHOLDS:
                for multiplier in MULTIPLIERS:
                    points.append(
                        _e3_point(
                            name=f"B{budget}_k{kappa}_t{threshold}_m{multiplier}",
                            B=budget,
                            kappa=kappa,
                            threshold=threshold,
                            multiplier=multiplier,
                        )
                    )
    for budget in BUDGETS:
        for kappa in KAPPAS:
            for threshold in THRESHOLDS:
                for multiplier in (0.75, 0.5):
                    points.append(
                        _e3_point(
                            name=f"B{budget}_k{kappa}_g3t{threshold + 1}_m{multiplier}",
                            B=budget,
                            kappa=kappa,
                            group3_threshold=threshold + 1,
                            group3_multiplier=multiplier,
                        )
                    )
    return points


def e3_grid_stage2() -> list[dict]:
    """Group 4/5 points only. Used when a comparison must reproduce the Stage 2 grid."""
    return [point for point in e3_grid() if point.get("group3_multiplier") is None]


def attenuation_grid() -> list[dict]:
    """B × κ × multiplier, plus identity. Used by E1 and E2, which have no score threshold."""
    points = [identity_point()]
    for budget in BUDGETS:
        for kappa in KAPPAS:
            for multiplier in MULTIPLIERS:
                points.append(
                    {
                        "name": f"B{budget}_k{kappa}_m{multiplier}",
                        "identity": False,
                        "B": budget,
                        "kappa": kappa,
                        "threshold": None,
                        "multiplier": multiplier,
                    }
                )
    return points


def propose_r2(_pack: list[dict], _point: dict) -> list[dict]:
    """Scaffold. No distilled rubric exists, so every point is the identity edit."""
    return []


def apply_proposal(beta, block_ids, protected, proposal, X, point, allowed_scales=None) -> dict:
    if point.get("identity") or not proposal:
        return {"beta": np.asarray(beta, dtype=float).copy(), "accepted": [], "rejected": []}
    return validate_and_apply(
        beta,
        block_ids,
        protected,
        proposal,
        X,
        budget_b=int(point["B"]),
        kappa=float(point["kappa"]),
        allowed_scales=allowed_scales,
    )


def _predict(X_train, y_train, X_val, beta) -> np.ndarray:
    fitted = apply_p(X_train, y_train, beta)
    return sigmoid(fitted["intercept"] + X_val @ beta)


def _mean_brier(y, splits_and_probabilities) -> float:
    scores = [brier(y[val], probability) for val, probability in splits_and_probabilities]
    return float(np.mean(scores)) if scores else float("nan")


def jaccard(left: set[str], right: set[str]) -> float:
    if not left and not right:
        return 1.0
    union = left | right
    if not union:
        return 1.0
    return len(left & right) / len(union)


def pairwise_jaccard(sets: list[set[str]]) -> dict:
    values = []
    for i in range(len(sets)):
        for j in range(i + 1, len(sets)):
            values.append(jaccard(sets[i], sets[j]))
    if not values:
        return {"n_pairs": 0, "min": None, "median": None, "max": None}
    array = np.asarray(values, dtype=float)
    return {
        "n_pairs": int(len(values)),
        "min": float(array.min()),
        "median": float(np.median(array)),
        "max": float(array.max()),
    }


def _e3_proposal(pack, config, point) -> list[dict]:
    if point.get("identity"):
        return []
    return propose_e3(
        pack,
        config,
        threshold=point.get("threshold"),
        multiplier=point.get("multiplier"),
        group3_threshold=point.get("group3_threshold"),
        group3_multiplier=point.get("group3_multiplier"),
    )


_POINT_KEYS = (
    "name",
    "identity",
    "B",
    "kappa",
    "threshold",
    "multiplier",
    "group3_threshold",
    "group3_multiplier",
)


def _accepted_blocks(result: dict) -> set[str]:
    return {
        str(edit["block_id"])
        for edit in result.get("accepted", [])
        if edit.get("scale", 1.0) != 1.0 and not edit.get("abstain")
    }


def select_family(
    prepared: list[dict],
    y: np.ndarray,
    block_ids: list[str],
    protected: set[str],
    points: list[dict],
    propose,
) -> dict:
    """Inner-fold argmin of mean validation Brier. Identity is one of the points.

    ``prepared`` items have train, val, beta, pack, and the full X is closed over
    by the caller via those index arrays. Each item also carries X.
    """
    per_point = []
    edited_sets: list[set[str]] = []
    allowed = ActionSpace().by_block(prepared[0]["pack"]) if prepared else None
    for point in points:
        fold_scores = []
        edited: set[str] = set()
        stored = []
        for item in prepared:
            proposal = propose(item["pack"], point)
            result = apply_proposal(
                item["beta"],
                block_ids,
                protected,
                proposal,
                item["X"][item["train"]],
                point,
                allowed,
            )
            probability = _predict(item["X"][item["train"]], y[item["train"]], item["X"][item["val"]], result["beta"])
            fold_scores.append(brier(y[item["val"]], probability))
            edited |= _accepted_blocks(result)
            stored.append(result)
        per_point.append(
            {
                "point": {key: point.get(key) for key in _POINT_KEYS},
                "mean_brier": float(np.mean(fold_scores)) if fold_scores else float("nan"),
                "fold_brier": [float(value) for value in fold_scores],
                "edited_blocks": sorted(edited),
                "_results": stored,
            }
        )
        edited_sets.append(edited)
    means = [row["mean_brier"] for row in per_point]
    best_index = int(np.nanargmin(means))
    for row in per_point:
        row.pop("_results", None)
    return {
        "selected_index": best_index,
        "selected": per_point[best_index]["point"],
        "selected_mean_brier": per_point[best_index]["mean_brier"],
        "selected_edited_blocks": per_point[best_index]["edited_blocks"],
        "n_points": len(points),
        "identity_mean_brier": next(row["mean_brier"] for row in per_point if row["point"]["identity"]),
        "jaccard": pairwise_jaccard(edited_sets),
        "points": [{key: value for key, value in row.items() if key != "_results"} for row in per_point],
    }


def r1_over_seeds(
    prepared: list[dict],
    y: np.ndarray,
    block_ids: list[str],
    protected: set[str],
    *,
    n_seeds: int,
    base_seed: int,
    selected_results: list[dict],
    budget_b: int,
    kappa: float,
) -> dict:
    """Matched-budget random edits. One draw per seed. The budget matches the selected edit."""
    seed_means = []
    for offset in range(n_seeds):
        fold_scores = []
        for item, selected in zip(prepared, selected_results):
            accepted = [
                edit for edit in selected.get("accepted", []) if edit.get("scale", 1.0) != 1.0 and not edit.get("abstain")
            ]
            scales = [float(edit["scale"]) for edit in accepted]
            allowed = ActionSpace().by_block(item["pack"])
            proposal = random_edits(
                item["pack"],
                n_edits=len(scales),
                scales=scales or [0.5],
                seed=base_seed + offset,
                allowed_scales=allowed,
            )
            result = apply_proposal(
                item["beta"],
                block_ids,
                protected,
                proposal,
                item["X"][item["train"]],
                {"identity": not proposal, "B": budget_b, "kappa": kappa},
                allowed,
            )
            probability = _predict(item["X"][item["train"]], y[item["train"]], item["X"][item["val"]], result["beta"])
            fold_scores.append(brier(y[item["val"]], probability))
        seed_means.append(float(np.mean(fold_scores)) if fold_scores else float("nan"))
    array = np.asarray(seed_means, dtype=float)
    return {
        "seeds": n_seeds,
        "mean_brier": float(np.mean(array)) if len(array) else float("nan"),
        "sd_brier": float(np.std(array, ddof=1)) if len(array) > 1 else 0.0,
        "min_brier": float(np.min(array)) if len(array) else float("nan"),
        "max_brier": float(np.max(array)) if len(array) else float("nan"),
        "seed_briers": [float(value) for value in array],
    }


def l_versus_b0(b0: dict, language: dict) -> dict:
    """S1 contrast on whatever fold these two score dicts describe."""
    per = {}
    for lineage, value in b0.get("per_lineage_brier", {}).items():
        other = language.get("per_lineage_brier", {}).get(lineage)
        per[lineage] = None if other is None else float(other - value)
    return {
        "macro_brier_L_minus_B0": float(language["macro_brier"] - b0["macro_brier"]),
        "brier_L_minus_B0": float(language["brier"] - b0["brier"]),
        "per_lineage_brier_L_minus_B0": per,
    }


def score_deterministic_grids(
    prepared: list[dict],
    y: np.ndarray,
    block_ids: list[str],
    protected: set[str],
    e3_config: dict,
    *,
    e1_difference: float,
    r1_seeds: int = 200,
    r1_base_seed: int = 20261110,
) -> dict:
    """Select E1–E3 and the R2 scaffold. E4 and E5 are scored by the caller from E3's blocks.

    R1 is not selected; it is drawn at the budget of the selected E3 point.
    """
    e3 = select_family(
        prepared,
        y,
        block_ids,
        protected,
        e3_grid(),
        lambda pack, point: _e3_proposal(pack, e3_config, point),
    )
    e2 = select_family(
        prepared,
        y,
        block_ids,
        protected,
        attenuation_grid(),
        lambda pack, point: [] if point.get("identity") else propose_e2(pack, multiplier=point["multiplier"]),
    )
    e1 = select_family(
        prepared,
        y,
        block_ids,
        protected,
        attenuation_grid(),
        lambda pack, point: []
        if point.get("identity")
        else propose_e1(pack, difference_min=e1_difference, multiplier=point["multiplier"]),
    )
    r2_points = [identity_point()]
    r2 = select_family(
        prepared,
        y,
        block_ids,
        protected,
        r2_points,
        lambda pack, point: propose_r2(pack, point),
    )
    # Rebuild the selected E3 application so R1 can match its budget per split.
    selected = e3["selected"]
    selected_results = []
    for item in prepared:
        allowed = ActionSpace().by_block(item["pack"])
        proposal = _e3_proposal(item["pack"], e3_config, selected)
        selected_results.append(
            apply_proposal(
                item["beta"], block_ids, protected, proposal, item["X"][item["train"]], selected, allowed
            )
        )
    if selected.get("identity"):
        r1_budget, r1_kappa = 5, 0.25
    else:
        r1_budget, r1_kappa = int(selected["B"]), float(selected["kappa"])
    r1 = r1_over_seeds(
        prepared,
        y,
        block_ids,
        protected,
        n_seeds=r1_seeds,
        base_seed=r1_base_seed,
        selected_results=selected_results,
        budget_b=r1_budget,
        kappa=r1_kappa,
    )
    # The point table is large. Keep the summary and the selected point's blocks.
    def _compact(result: dict) -> dict:
        return {key: value for key, value in result.items() if key != "points"} | {
            "point_mean_briers": [
                {
                    "name": row["point"]["name"],
                    "mean_brier": row["mean_brier"],
                    "n_edited": len(row["edited_blocks"]),
                    "edited_blocks": row["edited_blocks"],
                }
                for row in result["points"]
            ]
        }

    return {
        "E1": _compact(e1),
        "E2": _compact(e2),
        "E3": _compact(e3),
        "R2": _compact(r2),
        "R1": r1,
        "e3_selected_results_blocks": [sorted(_accepted_blocks(result)) for result in selected_results],
        "r2_scaffold": "No distilled rubric. The R2 grid contains only the identity edit.",
    }


def e4_e5_from_e3_blocks(
    prepared: list[dict],
    y: np.ndarray,
    block_ids: list[str],
    protected: set[str],
    e3_blocks_per_split: list[list[str]],
    *,
    fit_kwargs: dict,
    budget_b: int,
    kappa: float,
) -> dict:
    """E4 masks the selected E3 blocks. E5 refits without them. Identity is the alternative."""
    from models.logistic import fit_logistic

    e4_brier = []
    e5_brier = []
    identity_brier = []
    for item, blocks in zip(prepared, e3_blocks_per_split):
        identity_probability = _predict(item["X"][item["train"]], y[item["train"]], item["X"][item["val"]], item["beta"])
        identity_brier.append(brier(y[item["val"]], identity_probability))
        if blocks:
            allowed = ActionSpace().by_block(item["pack"]) if "pack" in item else None
            masked = validate_and_apply(
                item["beta"],
                block_ids,
                protected,
                [
                    {
                        "block_id": block,
                        "scale": 0.0 if allowed is None else min(allowed.get(block, (0.0,))),
                        "points": 1.0,
                    }
                    for block in blocks
                ],
                item["X"][item["train"]],
                budget_b=max(budget_b, len(blocks), 1),
                kappa=kappa,
                allowed_scales=allowed,
            )
            e4_probability = _predict(
                item["X"][item["train"]], y[item["train"]], item["X"][item["val"]], masked["beta"]
            )
        else:
            e4_probability = identity_probability
        e4_brier.append(brier(y[item["val"]], e4_probability))
        keep = np.array([block not in set(blocks) for block in block_ids])
        if blocks and keep.any() and len(np.unique(y[item["train"]])) > 1:
            beta_refit, intercept_refit = fit_logistic(item["X"][item["train"]][:, keep], y[item["train"]], **fit_kwargs)
            full = np.zeros_like(item["beta"])
            full[np.flatnonzero(keep)] = beta_refit
            e5_probability = sigmoid(intercept_refit + item["X"][item["val"]] @ full)
        else:
            e5_probability = identity_probability
        e5_brier.append(brier(y[item["val"]], e5_probability))

    def choose(candidate: list[float]) -> str:
        if float(np.mean(candidate)) < float(np.mean(identity_brier)) - 1e-15:
            return "mask_or_refit"
        return "identity"

    return {
        "identity_mean_brier": float(np.mean(identity_brier)),
        "E4_candidate_mean_brier": float(np.mean(e4_brier)),
        "E5_candidate_mean_brier": float(np.mean(e5_brier)),
        "E4_selected": choose(e4_brier),
        "E5_selected": choose(e5_brier),
    }
