"""Matched-budget random edits (arm R1). Seeds are an input, not a search."""

from __future__ import annotations

import numpy as np


def random_edits(
    pack: list[dict],
    *,
    n_edits: int,
    scales: list[float],
    seed: int,
) -> list[dict]:
    """Sample unprotected blocks and assign a permutation of ``scales``.

    Sampling weight is proportional to |beta_sum|, so large coefficients are
    matched more often than a uniform draw. The draw is fixed by ``seed``.
    """
    eligible = [row for row in pack if not row.get("protected")]
    if not eligible or n_edits <= 0:
        return []
    rng = np.random.default_rng(seed)
    weights = np.array([abs(float(row.get("beta_sum", 0.0))) + 1e-6 for row in eligible], dtype=float)
    weights = weights / weights.sum()
    take = min(n_edits, len(eligible))
    indexes = rng.choice(len(eligible), size=take, replace=False, p=weights)
    chosen_scales = list(scales)[:take]
    if len(chosen_scales) < take:
        chosen_scales = (chosen_scales * take)[:take]
    rng.shuffle(chosen_scales)
    edits = []
    for index, scale in zip(indexes, chosen_scales):
        row = eligible[int(index)]
        edits.append(
            {
                "block_id": row["block_id"],
                "scale": float(scale),
                "evidence_ids": ["random"],
                "rationale": "Matched-budget random edit.",
            }
        )
    return edits
