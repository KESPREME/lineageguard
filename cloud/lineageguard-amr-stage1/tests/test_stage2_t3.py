"""Identity is a selectable grid point, and R1 draws 200 seeds."""

from __future__ import annotations

import numpy as np

from core.config import study_config
from editors.grid import attenuation_grid, e3_grid, jaccard, score_deterministic_grids


def _signal_split():
    y = np.array([0, 0, 0, 0, 1, 1, 1, 1, 0, 0, 1, 1], dtype=float)
    X = y.reshape(-1, 1).astype(float)
    beta = np.array([6.0])
    pack = [
        {
            "block_id": "B1",
            "protected": False,
            "grade_after_rules": ["4"],
            "consequences": ["synonymous"],
            "stratum_carrier_fraction": {"S1": 0.5, "S2": 0.5},
            "blosum62_min": None,
            "beta_sum": 6.0,
        }
    ]
    prepared = [{"train": np.arange(0, 8), "val": np.arange(8, 12), "beta": beta, "pack": pack, "X": X}]
    return X, y, prepared, pack


def test_grids_contain_identity_and_the_protocol_budgets():
    points = e3_grid()
    assert points[0]["identity"] is True
    assert len(points) == 1 + 3 * 3 * 2 * 2 + 3 * 3 * 2 * 2
    assert all(point.get("group3_multiplier") is None for point in points[1:37])
    assert points[37]["group3_multiplier"] in (0.75, 0.5)
    assert {point["B"] for point in points if not point["identity"]} == {5, 10, 20}
    assert {point["kappa"] for point in points if not point["identity"]} == {0.1, 0.25, 0.5}
    assert len(attenuation_grid()) == 1 + 3 * 3 * 2


def test_identity_wins_when_the_only_edit_removes_a_useful_coefficient():
    _X, y, prepared, _pack = _signal_split()
    config = study_config()["editor"]["e3"]
    scored = score_deterministic_grids(
        prepared,
        y,
        ["B1"],
        set(),
        config,
        e1_difference=0.2,
        r1_seeds=200,
        r1_base_seed=7,
    )
    assert scored["E3"]["selected"]["identity"] is True
    assert scored["E3"]["selected_mean_brier"] <= scored["E3"]["identity_mean_brier"]
    assert scored["R1"]["seeds"] == 200
    assert scored["R2"]["selected"]["identity"] is True
    again = score_deterministic_grids(
        prepared, y, ["B1"], set(), config, e1_difference=0.2, r1_seeds=200, r1_base_seed=7
    )
    assert again["R1"]["mean_brier"] == scored["R1"]["mean_brier"]


def test_jaccard_of_equal_sets_is_one():
    assert jaccard(set(), set()) == 1.0
    assert jaccard({"B1"}, {"B1"}) == 1.0
    assert jaccard({"B1"}, {"B2"}) == 0.0
