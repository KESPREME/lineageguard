"""The Freeze-1 headroom veto. It does not read a fold.

AP-2: median over eligible pseudo-targets of H_oracle at the maximum over the
(B, κ) grid, compared with δ. δ is max(0.005, 0.05 × the unedited pseudo-target
Brier). The floor is not changed.

AP-2 does not name an action space. The mechanical call uses the common space
from AP-3, because that is the space every editor is held to. The Stage 2
Group 4/5 space is reported beside it and is not the call.
"""

from __future__ import annotations

import numpy as np


def delta_from_briers(source_briers: list[float], *, floor: float = 0.005, fraction: float = 0.05) -> dict:
    if not source_briers:
        raise ValueError("δ needs at least one unedited pseudo-target Brier.")
    median_brier = float(np.median(np.asarray(source_briers, dtype=float)))
    scaled = fraction * median_brier
    return {
        "median_unedited_brier": median_brier,
        "fraction": fraction,
        "scaled": scaled,
        "floor": floor,
        "floor_binds": scaled < floor,
        "delta": float(max(floor, scaled)),
    }


def h_oracle_max(at_budget_by_kappa: list[dict]) -> float:
    """Maximum greedy gain over κ and over B in {5, 10, 20}."""
    gains = []
    for path in at_budget_by_kappa:
        for budget in ("5", "10", "20"):
            gains.append(float(path["at_budget"][budget]["delta_brier"]))
    if not gains:
        raise ValueError("An oracle path is empty.")
    return float(max(gains))


def family_a_call(records: list[dict], *, space: str) -> dict:
    """records carry fold, lineage, eligible, h_oracle, b0_brier, h_e3, room."""
    eligible = [row for row in records if row["eligible"] and row["space"] == space]
    if not eligible:
        return {"space": space, "n_eligible": 0, "outcome": "no_eligible_pseudo_target"}
    delta = delta_from_briers([row["b0_brier"] for row in eligible])
    values = [float(row["h_oracle"]) for row in eligible]
    median_h = float(np.median(np.asarray(values, dtype=float)))
    vetoed = median_h < delta["delta"]
    return {
        "space": space,
        "n_eligible": len(eligible),
        "pseudo_targets": [
            {"fold": row["fold"], "lineage": row["lineage"], "h_oracle": row["h_oracle"], "b0_brier": row["b0_brier"]}
            for row in eligible
        ],
        "median_h_oracle": median_h,
        "min_h_oracle": float(min(values)),
        "max_h_oracle": float(max(values)),
        **delta,
        "vetoed": vetoed,
        "outcome": "insufficient_headroom" if vetoed else "headroom_met",
        "hypothesis_tested": not vetoed,
    }


def ap4_consequence(call: dict) -> dict:
    """The consequence written in AP-4. It does not change a threshold."""
    if call.get("outcome") != "insufficient_headroom":
        return {"applied": False, "outcome": call.get("outcome")}
    return {
        "applied": True,
        "label": "insufficient_headroom",
        "hypothesis_tested": False,
        "still_reported_descriptively": ["theta", "tost", "safety_coprimaries"],
        "lead": "Study B under its own veto",
        "secondaries": ["S3", "S4", "S5"],
    }


def pooled_room_bound(draws: list[np.ndarray], weights: list[float]) -> dict:
    """Sample-size-weighted mean of Room, then the 5th percentile of that mean.

    Section 12.4 names Room's pooled bootstrap lower bound and does not give
    the resampling formula. This uses the paired block-bootstrap draws already
    defined for a Brier difference. A value ≤ 0 is the protocol's
    "low expected LLM room" label. The hypothesis is still tested.
    """
    if not draws:
        return {"status": "not_computed"}
    stacked = np.vstack([np.asarray(draw, dtype=float) for draw in draws])
    weight = np.asarray(weights, dtype=float)
    weight = weight / weight.sum()
    pooled = weight @ stacked
    point = float(weight @ stacked.mean(axis=1))
    lower = float(np.quantile(pooled, 0.05))
    return {
        "status": "computed",
        "procedure": "sample-size-weighted mean of per-target Room draws; 5th percentile",
        "point": point,
        "lower_5th_percentile": lower,
        "low_expected_llm_room": lower <= 0.0,
        "hypothesis_still_tested": True,
    }
