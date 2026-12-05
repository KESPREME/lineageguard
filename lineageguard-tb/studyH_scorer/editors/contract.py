"""Edit contract: scales in {1, 0.75, 0.5, 0}, no sign flips, protected blocks locked."""

from __future__ import annotations

from collections import defaultdict

import numpy as np

SCALES = (1.0, 0.75, 0.5, 0.0)


def _block_index(block_ids: list[str]) -> dict[str, np.ndarray]:
    groups: dict[str, list[int]] = defaultdict(list)
    for index, block in enumerate(block_ids):
        groups[block].append(index)
    return {block: np.array(indexes, dtype=int) for block, indexes in groups.items()}


def contribution_change(X: np.ndarray, beta: np.ndarray, beta_new: np.ndarray) -> float:
    """Mean absolute change in the linear predictor, excluding the intercept."""
    if len(beta) == 0:
        return 0.0
    delta = X @ (beta - beta_new)
    return float(np.mean(np.abs(delta)))


def validate_and_apply(
    beta: np.ndarray,
    block_ids: list[str],
    protected_blocks: set[str],
    edits: list[dict],
    X: np.ndarray,
    *,
    budget_b: int,
    kappa: float,
    allowed_scales: dict[str, tuple[float, ...]] | None = None,
) -> dict:
    """Apply accepted edits. Rejected items stay at scale 1 and are counted.

    Budget rejections are deterministic: items are considered in block_id
    order, and an item that would exceed B or kappa is rejected.
    """
    beta = np.asarray(beta, dtype=float).copy()
    beta_new = beta.copy()
    groups = _block_index(block_ids)
    rejected: list[dict] = []
    accepted: list[dict] = []
    # Caller order is the priority order. Editors sort before calling.
    ordered = list(edits)
    for item in ordered:
        block = str(item.get("block_id", ""))
        if item.get("abstain") is True:
            accepted.append({"block_id": block, "scale": 1.0, "abstain": True})
            continue
        scale = item.get("scale", 1.0)
        reason = None
        try:
            scale = float(scale)
        except (TypeError, ValueError):
            reason = "scale_not_numeric"
        if reason is None and scale not in SCALES:
            reason = "scale_not_in_grid"
        if reason is None and scale < 0:
            reason = "sign_reversal"
        if reason is None and block not in groups:
            reason = "unknown_block"
        if reason is None and block in protected_blocks and scale != 1.0:
            reason = "protected_block"
        if reason is None and allowed_scales is not None and scale not in allowed_scales.get(block, ()):
            reason = "scale_not_in_action_space"
        if reason is not None:
            rejected.append({"block_id": block, "scale": scale, "reason": reason})
            continue
        if scale == 1.0:
            accepted.append({"block_id": block, "scale": 1.0})
            continue
        trial = beta_new.copy()
        trial[groups[block]] = scale * beta[groups[block]]
        edited_blocks = {
            edit["block_id"]
            for edit in accepted
            if edit.get("scale", 1.0) != 1.0 and not edit.get("abstain")
        }
        edited_blocks.add(block)
        if len(edited_blocks) > budget_b:
            rejected.append({"block_id": block, "scale": scale, "reason": "budget_B"})
            continue
        if contribution_change(X, beta, trial) > kappa + 1e-12:
            rejected.append({"block_id": block, "scale": scale, "reason": "budget_kappa"})
            continue
        beta_new = trial
        accepted.append({"block_id": block, "scale": scale, "evidence_ids": item.get("evidence_ids", [])})
    return {
        "beta": beta_new,
        "accepted": accepted,
        "rejected": rejected,
        "n_edited_blocks": sum(1 for edit in accepted if edit.get("scale", 1.0) != 1.0 and not edit.get("abstain")),
        "kappa_used": contribution_change(X, beta, beta_new),
    }


def logit_offset_equivalent(X: np.ndarray, beta: np.ndarray, beta_new: np.ndarray) -> np.ndarray:
    """An LR edit is exactly the logit offset (beta_new - beta) · x."""
    return X @ (beta_new - beta)
