"""Stage 6 screen. The plan tag precedes the fit, and RIF/INH stay out of it."""

from __future__ import annotations

import json
import subprocess
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[1]


def test_plan_tag_precedes_the_fit():
    commit = subprocess.check_output(["git", "rev-parse", "stage6-screen-plan^{}"], cwd=ROOT, text=True).strip()
    committed_at = int(subprocess.check_output(["git", "show", "-s", "--format=%ct", commit], cwd=ROOT, text=True))
    gates = ROOT / "outputs" / "stage6" / "gates.json"
    assert gates.stat().st_mtime > committed_at
    plan = yaml.safe_load((ROOT / "config" / "stage6_screen.yaml").read_text(encoding="utf-8"))
    assert plan["inventory_file_sha256"]
    payload = json.loads(gates.read_text(encoding="utf-8"))
    assert payload["plan_commit"] == commit
    assert payload["sealed_files_opened"] is False
    assert payload["carried_forward"] == ["EMB"]
    assert "RIF" not in plan["eligible_drugs"]
    assert "INH" not in plan["eligible_drugs"]


def test_default_catalogue_loader_is_unchanged():
    from core.paths import RAW
    from features.catalogue import load_graded_list

    frame = load_graded_list(RAW / "who" / "web_annex_b.bin")
    assert set(frame["drug"]) == {"RIF", "INH"}


def test_emb_editor_did_not_touch_a_protected_coefficient():
    payload = json.loads((ROOT / "outputs" / "stage6" / "emb_editor.json").read_text(encoding="utf-8"))
    grok = [row["grok"] for row in payload["targets"] if "grok" in row]
    assert len(grok) == 3
    assert all(row["protected_coefficient_changed"] is False for row in grok)
    assert all(row["sign_safe"] is True for row in grok)
    assert payload["training_cutoff"] == "UNVERIFIED"
    assert payload["holm"] == "not_applied_one_drug"


def test_seal_key_is_still_in_place():
    key = ROOT / "data" / "custodian" / "seal.key"
    assert key.is_file()
    assert key.stat().st_size == 32
    assert not (ROOT / "config" / "custodian_recipient.txt").exists()
