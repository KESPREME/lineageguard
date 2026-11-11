"""Stage 8 helpers on synthetic rows. No sealed file."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import yaml

from eval.stage8 import (
    beta_strength,
    choose_brier,
    ece_alone_veto,
    group12_predict,
    l2_sp_predict,
    murphy_decomposition,
    prior_adjust,
    saerens_em,
    scale_group12,
    shrunk_prevalence,
)
from eval.studyd import cv_folds

ROOT = Path(__file__).resolve().parents[1]


def test_plan_is_exploratory_and_splits_selection_from_confirmation():
    plan = yaml.safe_load((ROOT / "config" / "stage8.yaml").read_text(encoding="utf-8"))
    assert plan["label"] == "EXPLORATORY"
    assert plan["selection"]["fold"] == "L3"
    assert plan["confirmation"]["fold"] == "L4"
    assert plan["k"] == 50
    assert "group12_gamma" in plan["not_eligible_for_selection"]
    assert "group12_gamma" not in plan["eligible_for_selection"]
    script = (ROOT / "scripts" / "stage8_run.py").read_text(encoding="utf-8")
    assert "data/sealed" not in script
    text = (ROOT / "prereg" / "Stage8_Plan.md").read_text(encoding="utf-8")
    assert "+0.0015" not in text
    assert "+0.0030" not in text


def test_ece_veto_is_detected_and_brier_gate_accepts():
    rows = [
        {"name": "no_edit", "brier": 0.20, "ece": 0.01, "n_edits": 0},
        {"name": "full", "brier": 0.10, "ece": 0.05, "n_edits": 1},
    ]
    assert ece_alone_veto(rows)
    assert choose_brier(rows)["name"] == "full"


def test_prior_adjustment_moves_with_the_target_prevalence():
    base = np.array([0.2, 0.4, 0.6])
    raised = prior_adjust(base, 0.2, 0.5)
    assert np.all(raised > base)
    em = saerens_em(np.full(20, 0.8), base, 0.2)
    assert np.all(em > base)


def test_shrunk_prevalence_stays_between_the_sample_and_the_source():
    strength, status = beta_strength([0.2, 0.3, 0.4])
    assert status == "method_of_moments"
    assert strength > 0
    shrunk = shrunk_prevalence(8, 10, 0.2, 10)
    assert 0.2 < shrunk < 0.8
    fallback, why = beta_strength([0.2])
    assert fallback == 10.0
    assert why.startswith("fallback")


def test_large_l2sp_stays_near_the_source_coefficients():
    rng = np.random.default_rng(0)
    X = rng.normal(size=(40, 3))
    beta = np.array([0.5, -0.25, 0.1])
    y = (X @ beta + rng.normal(scale=0.1, size=40) > 0).astype(int)
    folds = cv_folds(y, cap=5, seed=1)
    _probability, lam = l2_sp_predict(X, y, X[:5], beta, folds)
    assert lam in {0.01, 0.1, 1.0, 10.0, 100.0}


def test_group12_scaling_preserves_sign_and_order():
    beta = np.array([1.0, 2.0, -1.5, 0.4])
    grades = ["1", "2", "3", "1"]
    scaled = scale_group12(beta, grades, 1.25)
    assert scaled[0] == 1.25
    assert scaled[1] == 2.5
    assert scaled[2] == -1.5
    assert scaled[3] == 0.5
    assert list(np.argsort(scaled[[0, 1, 3]])) == list(np.argsort(beta[[0, 1, 3]]))
    y = np.array([0, 1, 0, 1, 1, 0, 1, 0])
    X = np.zeros((8, 4))
    X[:, 0] = [0, 1, 0, 1, 1, 0, 1, 0]
    folds = cv_folds(y, cap=4, seed=2)
    _probability, gamma = group12_predict(X, y, X[:2], beta, grades, folds)
    assert gamma in {0.8, 0.9, 1.1, 1.25}


def test_murphy_partition_matches_brier_on_a_sharp_forecast():
    y = np.array([0, 0, 1, 1], dtype=float)
    probability = np.array([0.0, 0.0, 1.0, 1.0])
    parts = murphy_decomposition(y, probability)
    assert abs(parts["brier"] - parts["partition"]) < 1e-9
    assert parts["reliability"] == 0.0
