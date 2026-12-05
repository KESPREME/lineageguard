"""Stage 6 screen. The plan tag precedes the fit, and RIF/INH stay out of it."""

from __future__ import annotations

import json
import subprocess
from pathlib import Path

import yaml

from core.hashing import sha256_file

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


def test_reseal_v2_refuses_without_confirmation():
    result = subprocess.run(
        ["python3", str(ROOT / "scripts" / "custodian_reseal_v2.py")],
        capture_output=True,
        text=True,
    )
    assert result.returncode == 2
    assert "Refusing" in result.stderr
    key = ROOT / "data" / "custodian" / "seal.key"
    assert not key.exists()


def test_reseal_manifest_matches_ciphertexts_and_keeps_the_old_key():
    key = ROOT / "data" / "custodian" / "seal.key"
    assert not key.exists()
    manifest_path = ROOT / "data" / "custodian" / "reseal_manifest.json"
    text = manifest_path.read_text(encoding="utf-8")
    assert "BINARY_PHENOTYPE" not in text
    assert "UNIQUEID" not in text
    manifest = json.loads(text)
    assert manifest["round_trip_decrypt"] == "PASSED_AS_REPORTED_BY_CUSTODIAN"
    assert manifest["old_key"]["deleted"] is True
    assert manifest["lgseal_retired"]["decryptable"] is False
    assert manifest["lgseal_retired"]["files_left_in_place"] is True
    assert manifest["recipient_sha256"] == "6112c1d979d92b1cde739d53a499247d30a9c1c939cabfdb6e59ead1eedafe9d"
    assert len(manifest["artifacts"]) == 8
    for row in manifest["artifacts"]:
        assert sha256_file(ROOT / row["path"]) == row["old_ciphertext_sha256"]
        assert sha256_file(ROOT / row["new_path"]) == row["new_ciphertext_sha256"]
        assert row["old_ciphertext_nbytes"] - row["plaintext_nbytes"] == 23
        assert len(row["plaintext_sha256"]) == 64
    canary = manifest["canary"]
    assert sha256_file(ROOT / canary["path"]) == canary["ciphertext_sha256"]
    assert "canary_string" not in canary


def test_seal_key_was_shredded():
    key = ROOT / "data" / "custodian" / "seal.key"
    assert not key.exists()
    recipient = (ROOT / "config" / "custodian_recipient.txt").read_text(encoding="utf-8").strip()
    assert recipient == "age1lmcpuc3afvpr0thk94ly05r0swjzwf730jp2037n9n6tnqyxm56q7w4adl"
    assert "\n" not in recipient
