"""Study D helpers. Synthetic rows only. No sealed file and no real label."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import yaml

from eval.studyd import (
    apply_block_multipliers,
    choose_candidate,
    clears_bar,
    ece,
    museamr_frozen_head,
    sample_k,
)
from postprocess.intercept import refit_intercept, sigmoid

ROOT = Path(__file__).resolve().parents[1]


def test_ece_is_zero_when_probabilities_match_the_labels():
    y = np.array([0, 0, 1, 1], dtype=float)
    assert ece(y, y.copy()) == 0.0


def test_sample_k_keeps_both_classes():
    y = np.array([0, 0, 0, 1, 1, 1])
    chosen = sample_k(y, 4, np.random.default_rng(1))
    assert len(chosen) == 4
    assert int(y[chosen].sum()) >= 2
    assert 4 - int(y[chosen].sum()) >= 2


def test_acceptance_keeps_no_edit_when_ece_gets_worse():
    chosen = choose_candidate(
        [
            {"name": "no_edit", "brier": 0.20, "ece": 0.01, "n_edits": 0},
            {"name": "full", "brier": 0.10, "ece": 0.02, "n_edits": 2},
        ]
    )
    assert chosen["name"] == "no_edit"


def test_protected_and_grade45_upweight_are_rejected():
    beta = np.array([1.0, -2.0, 0.5])
    updated, accepted, rejected = apply_block_multipliers(
        beta,
        ["keep", "locked", "grade45"],
        [
            {"block_id": "locked", "multiplier": 0.5},
            {"block_id": "grade45", "multiplier": 1.5},
            {"block_id": "keep", "multiplier": 1.25},
        ],
        protected={"locked"},
        ahpc=set(),
        grade45={"grade45"},
    )
    assert accepted == [{"block_id": "keep", "multiplier": 1.25}]
    assert updated[0] == 1.25
    assert updated[1] == -2.0
    assert updated[2] == 0.5
    assert {row["reason"] for row in rejected} == {"protected", "grade_4_5_upweight"}


def test_frozen_head_uses_the_k_labels_and_keeps_the_coefficients():
    beta = np.array([2.0])
    x_source = np.array([[0.0], [0.0], [1.0], [1.0]])
    y_source = np.array([0, 0, 0, 1])
    x_k = np.array([[0.0], [1.0], [1.0], [1.0]])
    y_k = np.array([0, 1, 1, 1])
    x_out = np.array([[1.0]])
    source_intercept = refit_intercept(x_source @ beta, y_source)
    head = museamr_frozen_head(x_k, y_k, x_out, beta)
    k_intercept = refit_intercept(x_k @ beta, y_k)
    assert head.shape == (1,)
    assert abs(float(head[0]) - float(sigmoid(k_intercept + 2.0))) < 1e-12
    assert abs(k_intercept - source_intercept) > 1e-6


def test_clearance_needs_the_point_and_the_lower_bound():
    assert clears_bar({"mean": 0.006, "ci95": [0.001, 0.01]})
    assert not clears_bar({"mean": 0.006, "ci95": [-0.001, 0.01]})
    assert not clears_bar({"mean": 0.004, "ci95": [0.001, 0.01]})


def test_recorded_dev_result_does_not_clear_the_bar():
    import json

    from eval.studyd import clears_bar, tost_equivalent

    data = json.loads((ROOT / "outputs" / "stage7" / "studyd_results.json").read_text(encoding="utf-8"))
    delta = data["primary"]["delta_vs_strongest"]
    assert data["sealed_files_opened"] is False
    assert data["primary"]["strongest_baseline"] == "museamr_frozen_head"
    assert data["clears_bar"] is False
    assert clears_bar(delta, delta=0.005) is False
    assert tost_equivalent(delta, delta=0.005) is True
    assert "UNIQUEID" not in (ROOT / "outputs" / "stage7" / "provenance.jsonl").read_text(encoding="utf-8")


def test_plan_records_the_frozen_head_and_the_protocols_that_are_not_used():
    plan = yaml.safe_load((ROOT / "config" / "studyd.yaml").read_text(encoding="utf-8"))
    assert "museamr_frozen_head" in plan["baselines"]
    note = " ".join(plan["museamr_frozen_head"]["not_done"])
    assert "10%" in note
    assert "1:5" in note
    assert "L1-L4" in plan["lolo"]
    script = (ROOT / "scripts" / "studyd_run.py").read_text(encoding="utf-8")
    assert "data/sealed" not in script
    assert "museamr_frozen_head" in script
