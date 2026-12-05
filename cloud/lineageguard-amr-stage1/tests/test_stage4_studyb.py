"""Study B mechanics on synthetic arrays. No CRyPTIC label is read."""

from __future__ import annotations

import subprocess
from pathlib import Path

import numpy as np
import pytest

from editors.contract import validate_and_apply
from studyb.lk import assert_no_isolate_rows, support_count_pack
from studyb.veto import ap11_call, seed_count
from studyb.sampler import draw_support, neighbour_blocks, query_rows

ROOT = Path(__file__).resolve().parents[1]


def test_support_and_query_do_not_share_a_block():
    rng = np.random.default_rng(0)
    # Ten blocks of 5 isolates. Some blocks are pure R or pure S so redraws happen.
    block = np.repeat([f"B{i}" for i in range(10)], 5)
    y = np.zeros(50)
    y[:20] = 1
    first = draw_support(block, y, n=10, seed=20261111)
    second = draw_support(block, y, n=10, seed=20261111)
    assert first["support_rows"].tolist() == second["support_rows"].tolist()
    assert len(first["support_rows"]) == 10
    mapping = {f"B{i}": "C0" if i < 3 else f"C{i}" for i in range(10)}
    excluded = neighbour_blocks(first["support_blocks"], mapping)
    query = query_rows(block, np.ones(50, dtype=bool), excluded)
    assert set(block[first["support_rows"]].tolist()).isdisjoint(set(block[query].tolist()))
    assert first["redraw_rate"] >= 0


def test_lk_pack_has_counts_only():
    pack = support_count_pack(["B1", "B2"], [[0, 1], []], [1, 0, 1])
    assert_no_isolate_rows(pack)
    assert pack[0]["support_resistant"] == 1
    assert pack[0]["support_susceptible"] == 1
    with pytest.raises(RuntimeError):
        assert_no_isolate_rows([{"block_id": "B1", "UNIQUEID": "x"}])


def test_protected_coefficient_is_unchanged():
    beta = np.array([1.5, -0.4, 0.2])
    X = np.ones((6, 3))
    edits = [{"block_id": "P", "scale": 0.0}, {"block_id": "G", "scale": 0.5}]
    result = validate_and_apply(
        beta,
        ["P", "G", "G"],
        {"P"},
        edits,
        X,
        budget_b=5,
        kappa=10,
        allowed_scales={"P": (1.0,), "G": (1.0, 0.75, 0.5, 0.0)},
    )
    assert result["beta"][0] == pytest.approx(1.5)
    assert result["beta"][1] == pytest.approx(-0.2)


def test_seed_count_uses_time_only_and_the_veto_uses_the_median():
    assert seed_count(1.0, 6) == 50
    assert seed_count(400.0, 6) == 10
    call = ap11_call([0.001, 0.002, 0.009], 0.005)
    assert call["outcome"] == "insufficient_headroom"
    assert call["hypothesis_tested"] is False


def test_custodian_runner_refuses_without_confirmation():
    result = subprocess.run(["python3", str(ROOT / "scripts" / "studyB_custodian.py")], capture_output=True, text=True)
    assert result.returncode == 2
    assert "Refusing" in result.stderr
    from scripts.studyB_custodian import score_synthetic

    scored = score_synthetic([0, 1, 0, 1], [0.2, 0.8, 0.2, 0.8], [0.0, 1.0, 0.0, 1.0])
    assert scored["delta_brier"] > 0
    assert scored["lk_ran"] is False
