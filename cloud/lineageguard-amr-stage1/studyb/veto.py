"""AP-11. The median is compared with δ. A positive Room bound does not override that call."""

from __future__ import annotations

import numpy as np

from eval.headroom import pooled_room_bound


def seed_count(seconds_per_draw: float, n_targets: int, *, cap_hours: float = 24.0) -> int:
    """Time only. Both the n=50 list and the n=20 list are shortened together.

    The projection is one draw, times the targets, times two support sizes,
    times 50 seeds.
    """
    projected_hours = seconds_per_draw * n_targets * 2 * 50 / 3600.0
    return 10 if projected_hours > cap_hours else 50


def mean(values: list[float]) -> float | None:
    if not values:
        return None
    return float(np.mean(np.asarray(values, dtype=float)))


def sd(values: list[float]) -> float | None:
    if len(values) < 2:
        return None
    return float(np.std(np.asarray(values, dtype=float), ddof=1))


def hierarchical_room(draws: list[dict], replicates: int, seed: int) -> np.ndarray:
    """Resample draws, then query blocks, and return one Room per replicate.

    Room on a resampled query is the mean F4 squared error minus the mean
    oracle squared error. A positive value means the oracle still beats F4.
    """
    rng = np.random.default_rng(seed)
    if not draws:
        return np.zeros(replicates)
    out = np.empty(replicates, dtype=float)
    n = len(draws)
    for replicate in range(replicates):
        chosen = rng.integers(0, n, size=n)
        rooms = np.empty(n, dtype=float)
        for index, draw_index in enumerate(chosen):
            draw = draws[int(draw_index)]
            blocks = draw["query_blocks"]
            names = list(dict.fromkeys(blocks))
            picked = rng.choice(len(names), size=len(names), replace=True)
            rows = []
            groups: dict[str, list[int]] = {}
            for row, block in enumerate(blocks):
                groups.setdefault(block, []).append(row)
            for pick in picked:
                rows.extend(groups[names[int(pick)]])
            rows_arr = np.asarray(rows, dtype=int)
            rooms[index] = float(draw["se_f4"][rows_arr].mean() - draw["se_oracle"][rows_arr].mean())
        out[replicate] = float(rooms.mean())
    return out


def ap11_call(per_target_means: list[float], delta: float) -> dict:
    if not per_target_means:
        return {"outcome": "not_computed", "hypothesis_tested": False, "median": None}
    median = float(np.median(np.asarray(per_target_means, dtype=float)))
    fired = median < delta
    return {
        "median_h_oracle": median,
        "n_pseudo_targets": len(per_target_means),
        "delta": delta,
        "outcome": "insufficient_headroom" if fired else "headroom_met",
        "hypothesis_tested": not fired,
        "label": "H2-d: insufficient headroom" if fired else "veto did not fire; confirmatory run waits for the custodian",
    }


def room_for_targets(target_draws: list[np.ndarray], weights: list[float]) -> dict:
    bound = pooled_room_bound(target_draws, weights)
    bound["low_room_sub_rule"] = (
        "not applicable as an override: AP-11 compares the median H_oracle with delta"
    )
    return bound
