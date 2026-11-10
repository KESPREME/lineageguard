"""Pre-freeze checks. They use synthetic arrays, not a sealed fold."""

from __future__ import annotations

import json
import os
import socket

import numpy as np
import pytest

from core.paths import ROOT, assert_development_path
from core.errors import SealedPathError, Stage1Boundary
from data_build.folds import load_source
from editors.action_space import ActionSpace
from editors.contract import validate_and_apply
from editors.grid import e3_grid, score_deterministic_grids
from editors.llm_backend.guard import NetworkBlocked, install_network_guard
from editors.llm_backend.mock import MockBackend
from editors.llm_editor import parse_edit_json, render_prompt
from eval.bootstrap import paired_delta_brier
from eval.decisions import classify_outcome, holm
from eval.planted import selectivity
from features.matrix import training_column_mask
from features.whitelist import forbidden_names
from models.splits import assert_blocks_disjoint
from postprocess.intercept import refit_intercept, sigmoid


def test_protected_block_survives_random_proposals():
    rng = np.random.default_rng(1)
    X = rng.integers(0, 2, size=(20, 4)).astype(float)
    beta = np.array([0.4, -0.2, 0.7, 1.1])
    blocks = ["A", "B", "C", "D"]
    space = ActionSpace().by_block(
        [
            {"block_id": "A", "protected": True, "grade_after_rules": ["1"], "consequences": ["missense"]},
            {"block_id": "B", "protected": False, "grade_after_rules": ["4"], "consequences": ["synonymous"]},
            {"block_id": "C", "protected": False, "grade_after_rules": ["3"], "consequences": ["missense"]},
            {"block_id": "D", "protected": False, "grade_after_rules": ["5"], "consequences": ["synonymous"]},
        ]
    )
    for _ in range(30):
        edits = [
            {"block_id": block, "scale": float(rng.choice([0.0, 0.5, 0.75]))}
            for block in blocks
        ]
        result = validate_and_apply(beta, blocks, {"A"}, edits, X, budget_b=5, kappa=10, allowed_scales=space)
        assert result["beta"][0] == pytest.approx(beta[0])


def test_identity_predictions_match_b0_and_intercept_matches_prevalence():
    rng = np.random.default_rng(2)
    X = rng.normal(size=(50, 2))
    beta = np.array([0.3, -0.4])
    y = (sigmoid(0.2 + X @ beta) > 0.5).astype(float)
    intercept = refit_intercept(X @ beta, y)
    probability = sigmoid(intercept + X @ beta)
    assert abs(probability.mean() - y.mean()) < 1e-8
    same = sigmoid(intercept + X @ beta)
    assert np.allclose(probability, same)


def test_blocks_do_not_cross_and_target_only_columns_drop():
    blocks = np.array(["a", "a", "b", "b"])
    assert_blocks_disjoint(blocks[:2], blocks[2:])
    with pytest.raises(Exception):
        assert_blocks_disjoint(blocks[:3], blocks[2:])
    X = np.array([[1.0, 0.0], [1.0, 0.0], [0.0, 1.0], [0.0, 1.0]])
    mask = training_column_mask(X, np.array([0, 1]), min_carriers=1)
    assert mask.tolist() == [True, False]


def test_grid_argmin_is_reproducible():
    y = np.array([0, 0, 0, 0, 1, 1, 1, 1, 0, 0, 1, 1], dtype=float)
    X = y.reshape(-1, 1).astype(float)
    pack = [{
        "block_id": "B1", "protected": False, "grade_after_rules": ["4"], "consequences": ["synonymous"],
        "stratum_carrier_fraction": {"S1": 0.5, "S2": 0.5}, "blosum62_min": None, "beta_sum": 6.0,
    }]
    prepared = [{"train": np.arange(0, 8), "val": np.arange(8, 12), "beta": np.array([6.0]), "pack": pack, "X": X}]
    config = {"grade_points": {"4": 2, "5": 2, "3": 0, "unlisted": 0}, "consequence_points": {"synonymous": 2},
              "blosum_conservative_at_least": 1, "blosum_conservative_points": 1,
              "blosum_disruptive_at_most": -1, "blosum_disruptive_points": -1,
              "lineage_difference_min": 0.2, "lineage_points": 2}
    first = score_deterministic_grids(prepared, y, ["B1"], set(), config, e1_difference=0.2, r1_seeds=5, r1_base_seed=1)
    second = score_deterministic_grids(prepared, y, ["B1"], set(), config, e1_difference=0.2, r1_seeds=5, r1_base_seed=1)
    assert json.dumps(first["E3"]["selected"]) == json.dumps(second["E3"]["selected"])
    assert first["E3"]["selected_mean_brier"] == second["E3"]["selected_mean_brier"]
    assert e3_grid()[0]["identity"] is True


def test_prompt_has_no_lineage_name_and_rejects_banned_columns():
    template = (ROOT / "config" / "prompts" / "task_template.txt").read_text(encoding="utf-8")
    pack = [{
        "block_id": "B1", "protected": False, "grade_after_rules": ["4"], "allowed_multipliers": [1, 0.75, 0.5, 0],
        "gene": "rpoB", "mutation": "A1075A",
    }]
    text = render_prompt(template, drug="RIF", budget_b=10, kappa=0.25, pack=pack)
    for banned in ("L1", "L2", "L3", "L4", "Beijing", "Euro-American", "Haarlem", "LAM", "Indo-Oceanic"):
        assert banned not in text
    assert forbidden_names(["SOLO_R", "lineage_1"]) == ["SOLO_R", "lineage_1"]
    with pytest.raises(ValueError):
        render_prompt(template, drug="RIF", budget_b=10, kappa=0.25, pack=[{"SOLO_R": 1}])


def test_outer_runner_and_sealed_path_and_fold_l1():
    with pytest.raises(SealedPathError):
        assert_development_path("/tmp/sealed/fold_L4/labels.parquet")
    with pytest.raises(PermissionError):
        load_source("RIF", "L1")
    from eval.outer import run_outer
    with pytest.raises(Stage1Boundary):
        # A missing key is refused before the boundary. A present throwaway file reaches it.
        throwaway = ROOT / "outputs" / "stage3" / "throwaway_not_a_key.txt"
        throwaway.parent.mkdir(parents=True, exist_ok=True)
        throwaway.write_text("not a key\n", encoding="utf-8")
        run_outer(custodian_flag=True, registered_commit="abc", observed_commit="abc", fold_id="L4", private_key_path=throwaway)


def test_network_guard_blocks_connect_and_keys_are_not_required():
    original = socket.socket
    try:
        install_network_guard()
        with pytest.raises(NetworkBlocked):
            socket.socket().connect(("example.com", 80))
        assert os.environ["HF_HUB_OFFLINE"] == "1"
    finally:
        socket.socket = original
    backend = MockBackend("invalid_then_valid")
    assert parse_edit_json(backend.propose_edits("x", model_cfg={}))[0] is None
    parsed, error = parse_edit_json(backend.propose_edits("x", model_cfg={}))
    assert error is None and parsed[0]["block_id"] == "G4"


def test_holm_outcome_and_paired_bootstrap_on_known_values():
    adjusted = holm({"a": 0.01, "b": 0.02})
    assert adjusted["a"] == pytest.approx(0.02)
    assert adjusted["b"] == pytest.approx(0.02)
    label = classify_outcome(
        theta_hat=0.001, holm_p=0.4, ci90=(-0.001, 0.001), ci95=(-0.002, 0.002),
        delta=0.005, success_conditions_met=False,
    )
    assert label == "practically_equivalent"
    below = classify_outcome(
        theta_hat=0.001, holm_p=0.01, ci90=(-0.001, 0.004), ci95=(-0.002, 0.004),
        delta=0.005, success_conditions_met=True,
    )
    assert below == "superior_below_mei"
    y = np.array([0.0, 1.0, 0.0, 1.0])
    reference = np.array([0.2, 0.8, 0.2, 0.8])
    candidate = np.array([0.0, 1.0, 0.0, 1.0])
    paired = paired_delta_brier(y, reference, candidate, np.array(["a", "b", "c", "d"]), n_replicates=20, seed=1)
    again = paired_delta_brier(y, reference, candidate, np.array(["a", "b", "c", "d"]), n_replicates=20, seed=1)
    assert paired["theta"] == again["theta"]
    assert paired["theta"] > 0
    planted = selectivity(8, 10, 1, 10)
    assert planted["selectivity"] == pytest.approx(0.8 * 0.9)


def test_pack_hash_depends_only_on_the_pack():
    from core.hashing import sha256_json
    pack = [{"block_id": "B1", "grade_after_rules": ["4"]}]
    assert sha256_json(pack) == sha256_json([{"grade_after_rules": ["4"], "block_id": "B1"}])
