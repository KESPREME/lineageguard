from __future__ import annotations

import numpy as np

from eval.metrics import brier


def _resample_indices(blocks: np.ndarray, rng: np.random.Generator) -> np.ndarray:
    unique = np.unique(blocks)
    groups = {block: np.flatnonzero(blocks == block) for block in unique}
    drawn = rng.choice(unique, size=len(unique), replace=True)
    return np.concatenate([groups[block] for block in drawn])


def paired_delta_brier(
    y: np.ndarray,
    probability_reference: np.ndarray,
    probability_candidate: np.ndarray,
    blocks: np.ndarray,
    *,
    n_replicates: int = 2000,
    seed: int = 20261110,
) -> dict:
    """Paired block bootstrap of Brier(reference) - Brier(candidate).

    Positive values favour the candidate. The one-sided p-value is
    (1 + count of replicates <= 0) / (B + 1).
    """
    y = np.asarray(y)
    blocks = np.asarray(blocks)
    rng = np.random.default_rng(seed)
    replicates = np.empty(n_replicates, dtype=float)
    for index in range(n_replicates):
        rows = _resample_indices(blocks, rng)
        replicates[index] = brier(y[rows], probability_reference[rows]) - brier(
            y[rows], probability_candidate[rows]
        )
    point = brier(y, probability_reference) - brier(y, probability_candidate)
    p_value = (1.0 + float(np.sum(replicates <= 0.0))) / (n_replicates + 1.0)
    return {
        "theta": float(point),
        "replicates_mean": float(replicates.mean()),
        "se": float(replicates.std(ddof=1)) if n_replicates > 1 else float("nan"),
        "ci95": [float(np.quantile(replicates, 0.025)), float(np.quantile(replicates, 0.975))],
        "ci90": [float(np.quantile(replicates, 0.05)), float(np.quantile(replicates, 0.95))],
        "lower95": float(np.quantile(replicates, 0.05)),
        "p_one_sided": float(p_value),
        "n_replicates": n_replicates,
    }


def macro_lineage_bootstrap(
    by_lineage: dict[str, dict],
    *,
    n_replicates: int = 2000,
    seed: int = 20261110,
) -> dict:
    """Equal-lineage mean of paired ΔBrier. Lineages are resampled separately."""
    rng = np.random.default_rng(seed)
    names = sorted(by_lineage)
    replicates = np.empty(n_replicates, dtype=float)
    for index in range(n_replicates):
        deltas = []
        for name in names:
            item = by_lineage[name]
            rows = _resample_indices(np.asarray(item["blocks"]), rng)
            y = np.asarray(item["y"])[rows]
            deltas.append(
                brier(y, np.asarray(item["reference"])[rows]) - brier(y, np.asarray(item["candidate"])[rows])
            )
        replicates[index] = float(np.mean(deltas))
    point_deltas = []
    for name in names:
        item = by_lineage[name]
        point_deltas.append(brier(item["y"], item["reference"]) - brier(item["y"], item["candidate"]))
    point = float(np.mean(point_deltas))
    p_value = (1.0 + float(np.sum(replicates <= 0.0))) / (n_replicates + 1.0)
    return {
        "theta": point,
        "per_lineage": {name: float(value) for name, value in zip(names, point_deltas)},
        "ci95": [float(np.quantile(replicates, 0.025)), float(np.quantile(replicates, 0.975))],
        "ci90": [float(np.quantile(replicates, 0.05)), float(np.quantile(replicates, 0.95))],
        "p_one_sided": float(p_value),
        "se": float(replicates.std(ddof=1)) if n_replicates > 1 else float("nan"),
        "n_replicates": n_replicates,
    }
