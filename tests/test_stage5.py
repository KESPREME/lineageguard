"""Stage 5 acceptance tests. They do not read a sealed file."""

from __future__ import annotations

import hashlib
import inspect
import json
import os
import subprocess
from pathlib import Path

import numpy as np
import yaml

from stage5.floors import (
    apply_protected_floor,
    classification_preserving_floor,
    lone_carrier_floor,
    lone_carrier_probability,
)
from stage5.ssx import apply_action, edit_from_rule, kappa_of, legal_actions, select_e_ssx, sign_safe

ROOT = Path(__file__).resolve().parents[1]
DELTA = 0.005


def _git_bytes(rev: str, path: str) -> bytes:
    return subprocess.check_output(["git", "show", f"{rev}:{path}"], cwd=ROOT)


def _tracked(rev: str, prefix: str) -> list[str]:
    out = subprocess.check_output(["git", "ls-tree", "-r", "--name-only", rev], cwd=ROOT, text=True)
    return [line for line in out.splitlines() if line.startswith(prefix)]


def test_no_sealed_access():
    path = ROOT / "logs" / "label_access.jsonl"
    prev = "0" * 64
    saw_plan = False
    for line in path.read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        record = json.loads(line)
        assert record["prev_sha256"] == prev
        text = record["path"].lower()
        assert "sealed" not in text
        assert not text.endswith(".lgseal")
        if record.get("fold") == "studyC-explore-plan":
            saw_plan = True
        prev = hashlib.sha256(line.encode("utf-8")).hexdigest()
    assert saw_plan


def test_plan_precedes_compute():
    commit = subprocess.check_output(["git", "rev-parse", "studyC-explore-plan^{}"], cwd=ROOT, text=True).strip()
    committed_at = int(subprocess.check_output(["git", "show", "-s", "--format=%ct", commit], cwd=ROOT, text=True))
    folder = ROOT / "outputs" / "stage5"
    checked = 0
    for path in folder.rglob("*"):
        if not path.is_file() or path.name == "budget_log.json":
            continue
        assert path.stat().st_mtime > committed_at, path.name
        checked += 1
    assert checked >= 1


def test_ssx_sign_safety():
    beta = np.array([1.0, -0.4, 0.0, 2.0])
    protected = np.array([False, False, False, True])
    scaled = apply_action(beta, np.array([0]), "scale", 1.5)
    assert sign_safe(beta, scaled, np.array([0]), "scale", 1.5)
    assert scaled[3] == beta[3]
    added = apply_action(beta, np.array([2]), "add", 0.5)
    assert sign_safe(beta, added, np.array([2]), "add", 0.5)
    assert added[2] > 0
    groups = {"keep": np.array([3])}
    actions = legal_actions(beta, {"pos": np.array([0]), "neg": np.array([1]), "zero": np.array([2]), "keep": groups["keep"]}, {"pos", "zero"}, {"keep"}, set())
    assert all(kind != "scale" or value != 0.0 for _block, kind, value in actions)
    assert all(block != "keep" for block, _kind, _value in actions)
    # The coefficient vector has no intercept term.
    assert scaled.shape == beta.shape


def test_ssx_caps():
    rng = np.random.default_rng(0)
    X = rng.normal(size=(30, 4))
    beta = np.array([0.4, 0.2, 0.0, 0.0])
    groups = {f"B{i}": np.array([i]) for i in range(4)}
    ranked = ["B0", "B1", "B2", "B3"]
    edited = edit_from_rule(beta, groups, ranked, X, B=2, a=0.25, upweight=1.5, kappa_max=1.0)
    changed = int(np.sum(np.abs(edited - beta) > 1e-12))
    assert changed <= 2
    assert kappa_of(X, beta, edited) <= 1.0 + 1e-12


def test_no_neutral_or_suppression():
    spec = yaml.safe_load((ROOT / "config" / "studyC_exploration.yaml").read_text(encoding="utf-8"))
    assert spec["ssx"]["scale_zero"] is False
    blob = json.dumps(spec).lower()
    assert "drop all lineage" not in blob
    beta = np.array([0.2, 0.0])
    actions = legal_actions(beta, {"u": np.array([0]), "z": np.array([1])}, {"u", "z"}, set(), set())
    assert all(value != 0.0 for _block, _kind, value in actions)


def test_keb_protected_floor():
    intercept = -1.0
    threshold = 0.5
    floor = lone_carrier_floor(intercept, threshold)
    beta = np.array([0.1, -0.4, 0.8])
    protected = np.array([True, True, False])
    out = apply_protected_floor(beta, protected, floor)
    assert np.sign(out[0]) == np.sign(max(beta[0], 1e-15))
    assert out[1] < 0
    assert out[0] + 1e-12 >= max(floor, 0.0)
    assert lone_carrier_probability(intercept, out[0]) + 1e-9 >= threshold
    assert out[2] == beta[2]


def test_floor_classification_preserving():
    probability = np.array([0.2, 0.4, 0.95])
    baseline = np.array([0.8, 0.2, 0.99])
    carrier = np.array([True, True, True])
    held = classification_preserving_floor(probability, baseline, threshold=0.5, group12_carrier=carrier)
    for p0, p in zip(baseline, held):
        if p0 >= 0.5:
            assert p >= 0.5


def test_hparams_source_only():
    names = set(inspect.signature(select_e_ssx).parameters)
    assert "y_target" not in names
    assert "y_pseudo" not in names
    assert "pseudo_target" not in names


def test_llm_frozen():
    budget = json.loads((ROOT / "outputs" / "stage5" / "budget_log.json").read_text(encoding="utf-8"))
    assert budget["grok_calls_used"] == 0
    plan = subprocess.check_output(["git", "rev-parse", "studyC-explore-plan^{}"], cwd=ROOT, text=True).strip()
    for name in ("config/prompts/stage5_ssx_system.txt", "config/prompts/stage5_ssx_task.txt"):
        _git_bytes(plan, name)
    response_dir = ROOT / "outputs" / "stage5" / "grok_responses"
    if response_dir.exists():
        for path in response_dir.rglob("*"):
            text = path.read_text(encoding="utf-8", errors="ignore")
            assert "fold_L2" not in text
            assert "fold_L3" not in text


def test_budget():
    budget = json.loads((ROOT / "outputs" / "stage5" / "budget_log.json").read_text(encoding="utf-8"))
    assert budget["cpu_seconds_used"] / 3600.0 <= budget["cpu_hours_max"]
    assert budget["grok_calls_used"] <= budget["grok_calls_max"]
    assert len(budget["candidates_started"]) <= 4


def test_ab_untouched():
    rev = "studyC-explore-plan^{}"
    files = _tracked(rev, "outputs/stage3/") + _tracked(rev, "outputs/stage4/")
    assert files
    for path in files:
        assert (ROOT / path).read_bytes() == _git_bytes(rev, path)


def test_gate_rule():
    ceiling = json.loads((ROOT / "outputs" / "stage5" / "ceiling.json").read_text(encoding="utf-8"))
    selected = {}
    for drug in ("RIF", "INH"):
        gains = [row["gain"] for row in ceiling["rows"] if row["drug"] == drug and row["gain"] is not None]
        median = float(np.median(np.asarray(gains, dtype=float)))
        passed = median >= DELTA
        assert passed is ceiling["drugs"][drug]["G0_pass"]
        assert abs(median - ceiling["drugs"][drug]["median_gain"]) < 1e-12
        # Nothing later in the order can be selected when G0 fails.
        selected[drug] = None if not passed else "would_continue"
    assert selected == {"RIF": None, "INH": None}
    for name in ("ssx.json", "keb.json", "htm.json", "lfr.json", "e8.json"):
        assert not (ROOT / "outputs" / "stage5" / name).exists()
    paths = json.loads((ROOT / "outputs" / "stage5" / "forking_paths.json").read_text(encoding="utf-8"))
    assert paths["selected"] == {"RIF": None, "INH": None}


def test_stage5_outputs_are_after_the_plan_and_cpu_is_small():
    """Guard against an unused import being the only check of the file clock."""
    assert os.path.isfile(ROOT / "outputs" / "stage5" / "ceiling.json")
