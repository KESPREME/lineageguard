"""The veto arithmetic on synthetic numbers. No fold is read."""

from __future__ import annotations

import numpy as np

from eval.headroom import ap4_consequence, delta_from_briers, family_a_call, pooled_room_bound


def test_floor_binds_when_five_percent_is_below_it():
    rule = delta_from_briers([0.038, 0.040])
    assert rule["floor_binds"] is True
    assert rule["delta"] == 0.005


def test_median_below_delta_is_the_mechanical_veto():
    records = [
        {"space": "common", "fold": "L2", "lineage": "L3", "eligible": True, "h_oracle": 0.001, "b0_brier": 0.04, "h_e3": 0.0, "room": 0.001},
        {"space": "common", "fold": "L4", "lineage": "L2", "eligible": True, "h_oracle": 0.004, "b0_brier": 0.04, "h_e3": 0.0, "room": 0.004},
        {"space": "common", "fold": "L4", "lineage": "L1", "eligible": False, "h_oracle": 0.02, "b0_brier": 0.04, "h_e3": 0.0, "room": 0.02},
    ]
    call = family_a_call(records, space="common")
    assert call["n_eligible"] == 2
    assert call["median_h_oracle"] == 0.0025
    assert call["outcome"] == "insufficient_headroom"
    assert ap4_consequence(call)["hypothesis_tested"] is False


def test_room_lower_bound_uses_the_draws():
    left = np.array([0.01, 0.01, -0.02])
    right = np.array([0.01, 0.01, 0.01])
    bound = pooled_room_bound([left, right], [10, 10])
    assert bound["low_expected_llm_room"] is True
    assert bound["hypothesis_still_tested"] is True
