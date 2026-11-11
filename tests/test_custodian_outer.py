"""Throwaway age identity and synthetic Study A aggregates. Real folds stay sealed."""

from __future__ import annotations

import json
import subprocess
from pathlib import Path

import pandas as pd
import pytest

from core.age_identity import resolve_identity
from data_build.folds import load_sealed_labels
from eval.outer import run_outer
from eval.study_a import descriptive_study_a, write_aggregate

ROOT = Path(__file__).resolve().parents[1]


def _age_identity(tmp_path: Path) -> tuple[Path, str]:
    key = tmp_path / "identity.txt"
    subprocess.run(["age-keygen", "-o", str(key)], check=True, capture_output=True)
    public = next(
        line.split()[-1] for line in key.read_text(encoding="utf-8").splitlines() if line.startswith("# public key:")
    )
    return key, public


def test_identity_inside_the_repo_is_refused(tmp_path: Path):
    inside = ROOT / "outputs" / "stage3" / "throwaway_not_a_key.txt"
    inside.parent.mkdir(parents=True, exist_ok=True)
    inside.write_text("not a key\n", encoding="utf-8")
    with pytest.raises(PermissionError, match="inside the repository"):
        resolve_identity(inside)


def test_symmetric_loader_still_requires_unseal(tmp_path, monkeypatch):
    from core.errors import UnsealRequired
    from core.sealing import encrypt, generate_key, load_key

    key_path = tmp_path / "seal.key"
    generate_key(key_path)
    key = load_key(key_path)
    blob = encrypt(b'[{"UNIQUEID":"a","BINARY_PHENOTYPE":"R","block_id":"b","LINEAGE_CODE":"L4"}]', key)
    fold = tmp_path / "fold_L4"
    fold.mkdir()
    (fold / "RIF_labels.lgseal").write_bytes(blob)
    monkeypatch.setattr("data_build.folds.SEALED", tmp_path)
    with pytest.raises(UnsealRequired):
        load_sealed_labels("RIF", "L4", key)


def test_outer_runner_still_stops(tmp_path: Path):
    key = tmp_path / "throwaway.key"
    key.write_bytes(b"q" * 32)
    with pytest.raises(Exception, match="does not evaluate"):
        run_outer(
            custodian_flag=True,
            registered_commit="abc",
            observed_commit="abc",
            fold_id="L4",
            private_key_path=key,
        )


def test_age_loader_and_descriptive_aggregates(tmp_path, monkeypatch):
    identity, public = _age_identity(tmp_path)
    labels = [
        {"UNIQUEID": "i1", "BINARY_PHENOTYPE": "R", "block_id": "b1", "LINEAGE_CODE": "L2"},
        {"UNIQUEID": "i2", "BINARY_PHENOTYPE": "S", "block_id": "b1", "LINEAGE_CODE": "L2"},
        {"UNIQUEID": "i3", "BINARY_PHENOTYPE": "R", "block_id": "b2", "LINEAGE_CODE": "L2"},
        {"UNIQUEID": "i4", "BINARY_PHENOTYPE": "S", "block_id": "b2", "LINEAGE_CODE": "L2"},
    ]
    plain = tmp_path / "plain.json"
    plain.write_text(json.dumps(labels), encoding="utf-8")
    cipher = tmp_path / "labels.age"
    subprocess.run(["age", "-r", public, "-o", str(cipher), str(plain)], check=True, capture_output=True)
    monkeypatch.setattr(
        "data_build.age_labels.SEALED",
        tmp_path,
    )
    fold = tmp_path / "fold_L2"
    fold.mkdir()
    target = fold / "RIF_labels.lgseal.age2"
    target.write_bytes(cipher.read_bytes())
    frame = load_sealed_labels("RIF", "L2", identity_path=identity)
    assert list(frame["BINARY_PHENOTYPE"]) == ["R", "S", "R", "S"]
    predictions = [
        {"id": row["UNIQUEID"], "p_reference": 0.5, "p_candidate": float(row["BINARY_PHENOTYPE"] == "R"),
         "threshold_reference": 0.5, "threshold_candidate": 0.5}
        for row in labels
    ]
    report = descriptive_study_a(
        pd.DataFrame(labels),
        predictions,
        drug="RIF",
        delta=0.005,
        m_se=0.02,
        m_sp=0.01,
        hypothesis_tested=False,
        min_resistant=1,
        n_replicates=40,
        seed=20261110,
    )
    assert report["label"] == "descriptive"
    assert report["hypothesis_tested"] is False
    assert report["theta"] == pytest.approx(0.25)
    assert report["tost"]["practically_equivalent"] is False
    assert report["confirmatory_lineages"] == ["L2"]
    out = tmp_path / "aggregate.json"
    write_aggregate(out, report)
    text = out.read_text(encoding="utf-8")
    assert "UNIQUEID" not in text
    assert "i1" not in text
    assert "BINARY_PHENOTYPE" not in text


def test_l1_stays_descriptive_even_with_many_resistant():
    labels = pd.DataFrame(
        {
            "UNIQUEID": [f"p{i}" for i in range(4)],
            "BINARY_PHENOTYPE": ["R", "R", "S", "S"],
            "block_id": ["b", "b", "c", "c"],
            "LINEAGE_CODE": ["L1", "L1", "L1", "L1"],
        }
    )
    predictions = [
        {"id": f"p{i}", "p_reference": 0.4, "p_candidate": 0.6, "threshold_reference": 0.5, "threshold_candidate": 0.5}
        for i in range(4)
    ]
    report = descriptive_study_a(
        labels,
        predictions,
        drug="INH",
        delta=0.005,
        m_se=0.02,
        m_sp=0.01,
        hypothesis_tested=False,
        min_resistant=1,
        n_replicates=20,
    )
    assert report["confirmatory_lineages"] == []
    assert report["descriptive_lineages"] == ["L1"]
    assert report["theta"] is None


def test_script_refuses_without_opening_real_folds():
    result = subprocess.run(
        ["python3", str(ROOT / "scripts" / "custodian_outer.py"), "--registered-commit", "abc", "--predictions", "/tmp/missing-predictions.json", "--output", "/tmp/missing-out.json"],
        capture_output=True,
        text=True,
    )
    assert result.returncode != 0
    assert "UNIQUEID" not in result.stdout
    assert "BINARY_PHENOTYPE" not in result.stdout
