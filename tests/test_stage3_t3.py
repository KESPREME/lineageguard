"""The validator, E3, R1 and the oracle share one action space."""

from __future__ import annotations

import numpy as np

from editors.action_space import ActionSpace
from editors.contract import validate_and_apply
from editors.deterministic import propose_e3
from editors.grid import e3_grid, e3_grid_stage2
from pilot.diagnostics import oracle_path


def _rows():
    return [
        {"block_id": "G4", "protected": False, "grade_after_rules": ["4"], "consequences": ["synonymous"],
         "stratum_carrier_fraction": {}, "blosum62_min": None},
        {"block_id": "G3", "protected": False, "grade_after_rules": ["3"], "consequences": ["missense"],
         "stratum_carrier_fraction": {}, "blosum62_min": None},
        {"block_id": "P", "protected": True, "grade_after_rules": ["1"], "consequences": ["missense"],
         "stratum_carrier_fraction": {}, "blosum62_min": None},
    ]


def test_allowed_multipliers_match_the_three_classes():
    space = ActionSpace()
    rows = {row["block_id"]: row for row in _rows()}
    assert space.allowed(rows["G4"]) == (1.0, 0.75, 0.5, 0.0)
    assert space.allowed(rows["G3"]) == (1.0, 0.75, 0.5)
    assert 0.0 not in space.allowed(rows["G3"])
    assert space.allowed(rows["P"]) == (1.0,)
    legacy = ActionSpace(legacy_group45_only=True)
    assert legacy.allowed(rows["G3"]) == (1.0,)
    assert legacy.attenuation_scales(rows["G4"]) == (0.75, 0.5, 0.0)


def test_validator_rejects_zero_on_a_group3_block_for_every_caller():
    space = ActionSpace()
    allowed = space.by_block(_rows())
    X = np.ones((4, 3))
    beta = np.array([1.0, 1.0, 1.0])
    result = validate_and_apply(
        beta,
        ["G4", "G3", "P"],
        {"P"},
        [{"block_id": "G3", "scale": 0.0}, {"block_id": "G4", "scale": 0.0}, {"block_id": "P", "scale": 0.5}],
        X,
        budget_b=5,
        kappa=10,
        allowed_scales=allowed,
    )
    reasons = {item["block_id"]: item["reason"] for item in result["rejected"]}
    assert reasons["G3"] == "scale_not_in_action_space"
    assert reasons["P"] == "protected_block"
    assert result["accepted"][0]["block_id"] == "G4"
    assert result["beta"][1] == beta[1]


def test_e3_branch_uses_threshold_plus_one_and_cannot_zero_group3():
    points = e3_grid()
    assert points[0]["identity"] is True
    branch = [point for point in points if point.get("group3_multiplier") is not None]
    assert branch
    assert {point["group3_multiplier"] for point in branch} == {0.75, 0.5}
    assert {point["group3_threshold"] for point in branch} == {3, 4}
    assert len(e3_grid_stage2()) == 1 + 3 * 3 * 2 * 2
    config = {
        "grade_points": {"4": 2, "5": 2, "3": 0, "unlisted": 0},
        "consequence_points": {"synonymous": 2, "missense": 0},
        "blosum_conservative_at_least": 1,
        "blosum_conservative_points": 1,
        "blosum_disruptive_at_most": -1,
        "blosum_disruptive_points": -1,
        "lineage_difference_min": 0.2,
        "lineage_points": 2,
    }
    edits = propose_e3(_rows(), config, threshold=None, multiplier=None, group3_threshold=1, group3_multiplier=0.0)
    assert all(edit["block_id"] != "G3" or edit["scale"] != 0.0 for edit in edits)
    # Group 3 has 0 annotation points, so threshold + 1 (at least 3) does not fire.
    quiet = propose_e3(_rows(), config, threshold=None, multiplier=None, group3_threshold=3, group3_multiplier=0.5)
    assert quiet == []


def test_oracle_stage2_switch_does_not_edit_group3():
    y = np.array([0.0, 0.0, 1.0, 1.0, 0.0, 1.0])
    X = np.column_stack([y, np.ones(len(y))])
    beta = np.array([3.0, -2.0])
    common = oracle_path(
        X[:4], y[:4], X[4:], y[4:], beta, ["G4", "G3"], set(), kappa=1.0, max_edits=2,
        block_scales={"G4": (1.0, 0.75, 0.5, 0.0), "G3": (1.0, 0.75, 0.5)},
    )
    legacy = oracle_path(
        X[:4], y[:4], X[4:], y[4:], beta, ["G4", "G3"], set(), kappa=1.0, max_edits=2,
        block_scales={"G4": (1.0, 0.75, 0.5, 0.0), "G3": (1.0,)},
    )
    common_blocks = {step["block"] for step in common["steps"]}
    legacy_blocks = {step["block"] for step in legacy["steps"]}
    assert "G3" not in legacy_blocks
    assert common["min_delta_brier"] >= -1e-12
