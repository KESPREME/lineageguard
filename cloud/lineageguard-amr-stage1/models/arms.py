"""Tier-1 arm scaffold. Scores are computed on caller-supplied development rows.

Nothing in this module reads a sealed store.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from editors.contract import logit_offset_equivalent
from editors.deterministic import edits_from_proposal, propose_e1, propose_e2, propose_e3
from editors.llm_editor import run_llm_editor
from editors.random_edit import random_edits
from eval.metrics import auroc, brier, log_loss, macro_brier, pr_auc
from features.pack import editor_pack, source_statistics
from models.logistic import fit_logistic, linear_predictor
from models.splits import inner_splits
from postprocess.apply import apply_p
from postprocess.intercept import fit_platt, sigmoid

TIER1_ARMS = (
    "B0",
    "B1",
    "B2",
    "E1",
    "E2",
    "E3",
    "E4",
    "E5",
    "C1",
    "R1",
    "L",
    "O1",
)


def _metrics(y: np.ndarray, probability: np.ndarray, lineage: np.ndarray) -> dict:
    per = {}
    for name in sorted(set(np.asarray(lineage).tolist())):
        mask = np.asarray(lineage) == name
        per[str(name)] = brier(y[mask], probability[mask])
    return {
        "brier": brier(y, probability),
        "macro_brier": macro_brier(per),
        "per_lineage_brier": per,
        "log_loss": log_loss(y, probability),
        "auroc": auroc(y, probability),
        "pr_auc": pr_auc(y, probability),
        "prevalence": float(np.mean(y)),
    }


def _predict(X_train, y_train, X_val, beta) -> np.ndarray:
    fitted = apply_p(X_train, y_train, beta)
    return sigmoid(fitted["intercept"] + X_val @ beta)


def rule_rates(
    X: np.ndarray,
    y: np.ndarray,
    protected_columns: np.ndarray,
    missingness_columns: np.ndarray,
) -> dict:
    """Source rates for the catalogue rule predictor. Indeterminate is separate."""
    y = np.asarray(y, dtype=float)
    prevalence = float(y.mean()) if len(y) else float("nan")
    called = X[:, protected_columns].sum(axis=1) > 0 if protected_columns.size else np.zeros(len(y), dtype=bool)
    missing = (
        X[:, missingness_columns].sum(axis=1) > 0 if missingness_columns.size else np.zeros(len(y), dtype=bool)
    )
    indeterminate = missing & ~called

    def rate(mask: np.ndarray) -> float:
        if not np.any(mask):
            return prevalence
        return float(y[mask].mean())

    return {
        "prevalence": prevalence,
        "p_positive": rate(called),
        "p_negative": rate(~called & ~indeterminate),
        "n_positive": int(called.sum()),
        "n_negative": int((~called & ~indeterminate).sum()),
        "n_indeterminate": int(indeterminate.sum()),
    }


def apply_rule(X: np.ndarray, rates: dict, protected_columns: np.ndarray, missingness_columns: np.ndarray) -> np.ndarray:
    called = X[:, protected_columns].sum(axis=1) > 0 if protected_columns.size else np.zeros(len(X), dtype=bool)
    missing = (
        X[:, missingness_columns].sum(axis=1) > 0 if missingness_columns.size else np.zeros(len(X), dtype=bool)
    )
    indeterminate = missing & ~called
    probability = np.full(len(X), rates["prevalence"], dtype=float)
    probability[called] = rates["p_positive"]
    probability[~called & ~indeterminate] = rates["p_negative"]
    return probability


def development_inner_scores(
    X: np.ndarray,
    y: np.ndarray,
    lineage: np.ndarray,
    sample_blocks: np.ndarray,
    features: pd.DataFrame,
    *,
    e3_config: dict,
    grid: list[dict],
    common_b: int,
    common_kappa: float,
    e1_difference: float,
    e1_multiplier: float,
    fit_kwargs: dict,
    prompt_template: str,
    drug: str,
    cache_dir: Path | None,
    random_seed: int,
    llm_pack: list[dict] | None = None,
    oracle_scales: tuple[float, ...] = (0.75, 0.5, 0.0),
    oracle_cap: int = 200,
) -> dict:
    """Inner leave-one-source-lineage scores. Not sealed-lineage results."""
    splits = inner_splits(lineage, y, sample_blocks, min_resistant=100)
    block_ids = features["block_id"].astype(str).tolist()
    protected_blocks = set(features.loc[features["protected"].astype(bool), "block_id"].astype(str))
    names = ("B0", "E3", "E1", "E2", "E4", "E5", "R1", "L", "B1", "B2")
    oof = {name: np.full(len(y), np.nan) for name in names}
    grid_probability = [np.full(len(y), np.nan) for _ in grid]
    oof_decision = np.full(len(y), np.nan)
    split_records = []
    prepared = []
    edited_blocks: set[str] = set()
    oracle_rows: list[dict] = []
    rule_columns = np.flatnonzero(
        features["protected"].to_numpy(dtype=bool) & features["kind"].isin(["variant", "aggregate"]).to_numpy()
    )
    missing_columns = np.flatnonzero(features["kind"].eq("missingness").to_numpy())

    for train, val in splits:
        beta, _intercept = fit_logistic(X[train], y[train], **fit_kwargs)
        stats = source_statistics(X[train], y[train], lineage[train], beta, features)
        pack = editor_pack(features, stats)
        val_probability = _predict(X[train], y[train], X[val], beta)
        oof["B0"][val] = val_probability
        oof["L"][val] = val_probability
        oof_decision[val] = linear_predictor(X[val], beta, 0.0)
        oof["B1"][val] = float(np.mean(y[train]))
        rates = rule_rates(X[train], y[train], rule_columns, missing_columns)
        oof["B2"][val] = apply_rule(X[val], rates, rule_columns, missing_columns)

        def edited_beta(proposal: list[dict]) -> tuple[np.ndarray, dict]:
            result = edits_from_proposal(
                beta, block_ids, protected_blocks, proposal, X[train], budget_b=common_b, kappa=common_kappa
            )
            return result["beta"], result

        e1_beta, _ = edited_beta(propose_e1(pack, difference_min=e1_difference, multiplier=e1_multiplier))
        e2_beta, _ = edited_beta(propose_e2(pack, multiplier=0.5))
        oof["E1"][val] = _predict(X[train], y[train], X[val], e1_beta)
        oof["E2"][val] = _predict(X[train], y[train], X[val], e2_beta)

        selected_here = None
        for index, point in enumerate(grid):
            proposal = propose_e3(
                pack, e3_config, threshold=point["threshold"], multiplier=point["multiplier"]
            )
            trial, result = edited_beta(proposal)
            grid_probability[index][val] = _predict(X[train], y[train], X[val], trial)
            selected_here = result
        # The winning point is not known until every split is scored. The
        # selected-point probabilities are copied after the loop.
        _ = selected_here
        split_records.append(
            {
                "train_rows": int(len(train)),
                "val_rows": int(len(val)),
                "val_lineages": sorted(set(lineage[val].tolist())),
                "val_brier_b0": float(brier(y[val], val_probability)),
            }
        )
        prepared.append({"train": train, "val": val, "beta": beta, "pack": pack})

    means = [
        float(np.nanmean(brier(y[np.isfinite(column)], column[np.isfinite(column)])))
        if np.isfinite(column).any()
        else float("nan")
        for column in grid_probability
    ]
    # brier() on the finite rows is what we want; nanmean of a scalar is the scalar.
    means = []
    for column in grid_probability:
        fold_briers = []
        for _train, val in splits:
            fold_briers.append(brier(y[val], column[val]))
        means.append(float(np.mean(fold_briers)) if fold_briers else float("nan"))
    best_index = int(np.nanargmin(means)) if means else 0
    best = grid[best_index]
    oof["E3"] = grid_probability[best_index]

    # E4, E5 and R1 use the selected point. This is a second fit per split.
    # It is the cost of not storing every candidate coefficient vector.
    for item in prepared:
        train = item["train"]
        val = item["val"]
        beta = item["beta"]
        pack = item["pack"]
        proposal = propose_e3(pack, e3_config, threshold=best["threshold"], multiplier=best["multiplier"])
        edited = edits_from_proposal(
            beta, block_ids, protected_blocks, proposal, X[train], budget_b=common_b, kappa=common_kappa
        )
        for edit in edited["accepted"]:
            if edit.get("scale", 1.0) != 1.0:
                edited_blocks.add(edit["block_id"])
        mask_proposal = [
            {"block_id": block, "scale": 0.0, "points": 1.0} for block in sorted(edited_blocks)
        ]
        # Mask only the blocks selected on this split, not blocks selected elsewhere.
        this_blocks = [edit["block_id"] for edit in edited["accepted"] if edit.get("scale", 1.0) != 1.0]
        masked = edits_from_proposal(
            beta,
            block_ids,
            protected_blocks,
            [{"block_id": block, "scale": 0.0, "points": 1.0} for block in this_blocks],
            X[train],
            budget_b=common_b,
            kappa=common_kappa,
        )
        oof["E4"][val] = _predict(X[train], y[train], X[val], masked["beta"])
        drop = set(this_blocks)
        keep = np.array([block not in drop for block in block_ids])
        if keep.any() and len(np.unique(y[train])) > 1:
            beta_refit, intercept_refit = fit_logistic(X[train][:, keep], y[train], **fit_kwargs)
            full = np.zeros_like(beta)
            full[np.flatnonzero(keep)] = beta_refit
            oof["E5"][val] = sigmoid(intercept_refit + X[val] @ full)
        else:
            oof["E5"][val] = float(np.mean(y[train]))
        scales = [float(edit["scale"]) for edit in edited["accepted"] if edit.get("scale", 1.0) != 1.0]
        random_proposal = random_edits(pack, n_edits=len(scales), scales=scales or [0.5], seed=random_seed)
        random_applied = edits_from_proposal(
            beta, block_ids, protected_blocks, random_proposal, X[train], budget_b=common_b, kappa=common_kappa
        )
        oof["R1"][val] = _predict(X[train], y[train], X[val], random_applied["beta"])
        _ = mask_proposal
        from pilot.headroom import oracle_delta, unexplained_resistance

        block_abs: dict[str, float] = {}
        for index, block in enumerate(block_ids):
            block_abs[block] = max(block_abs.get(block, 0.0), abs(float(beta[index])))
        ranked = sorted(
            (block for block in block_abs if block not in protected_blocks and block_abs[block] > 0),
            key=lambda block: (-block_abs[block], block),
        )
        capped = ranked[:oracle_cap]
        # Restrict the search by zeroing the beta of blocks that are not candidates
        # is unnecessary: pass only the capped ids by replacing other unprotected
        # blocks' membership in the candidate list inside oracle_delta via a
        # temporary protected set.
        search_protected = set(protected_blocks) | (set(block_abs) - set(capped))
        delta = oracle_delta(
            X[train],
            y[train],
            X[val],
            y[val],
            beta,
            block_ids,
            search_protected,
            scales=oracle_scales,
            budget_b=common_b,
            kappa=common_kappa,
        )
        protected_columns = np.flatnonzero(features["protected"].to_numpy(dtype=bool))
        oracle_rows.append(
            {
                "val_lineages": sorted(set(lineage[val].tolist())),
                "h_oracle_delta_brier": delta,
                "h_e3_delta_brier": float(brier(y[val], oof["B0"][val]) - brier(y[val], oof["E3"][val])),
                "unexplained_resistance_fraction": unexplained_resistance(
                    X[val], y[val], protected_columns
                ),
                "oracle_candidates": len(capped),
                "oracle_candidates_available": len(ranked),
                "oracle_capped": len(ranked) > len(capped),
            }
        )

    observed = np.isfinite(oof_decision)
    platt_intercept, platt_slope = fit_platt(oof_decision[observed], y[observed])
    c1 = np.full(len(y), np.nan)
    c1[observed] = sigmoid(platt_intercept + platt_slope * oof_decision[observed])
    oof["C1"] = c1
    offset = logit_offset_equivalent(X, np.zeros(X.shape[1]), np.zeros(X.shape[1]))

    llm = run_llm_editor(
        task_template=prompt_template,
        drug=drug,
        pack=llm_pack if llm_pack is not None else pack,
        budget_b=common_b,
        kappa=common_kappa,
        n_runs=5,
        cache_dir=cache_dir,
        model_cfg={"backend": "stub", "snapshot_id": None, "temperature": 0},
    )
    covered = np.isfinite(oof["B0"])
    scores = {}
    for name, probability in oof.items():
        mask = covered & np.isfinite(probability)
        scores[name] = _metrics(y[mask], probability[mask], lineage[mask])
        scores[name]["rows"] = int(mask.sum())
    return {
        "label": "DEV-ONLY",
        "not_a_study_result": True,
        "splits": split_records,
        "e3_grid_mean_brier": means,
        "e3_selected": best,
        "scores": scores,
        "e3_blocks_edited_in_any_split": sorted(edited_blocks),
        "headroom": oracle_rows,
        "llm_stub": {
            "backend": llm["backend"],
            "prompt_hash": llm["prompt_hash"],
            "n_runs": llm["n_runs"],
            "n_aggregated_edits": len(llm["aggregated"]),
            "repairs": llm["repairs"],
        },
        "o1_noop_offset_is_zero": bool(np.allclose(offset, 0.0)),
        "platt_slope": float(platt_slope),
        "platt_intercept": float(platt_intercept),
        "r1_seeds_run": 1,
        "r1_seeds_protocol": 200,
    }
