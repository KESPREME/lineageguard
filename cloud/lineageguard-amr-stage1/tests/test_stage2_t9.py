"""Recipient sealing on throwaway keys. The real seal key is not touched."""

from __future__ import annotations

from pathlib import Path

import pytest

from core.age_seal import (
    generate_recipient,
    log_symmetric_key_retirement,
    open_with_private,
    plaintext_commitment,
    seal_to_public,
    write_commitment,
)
from eval.outer import run_outer

ROOT = Path(__file__).resolve().parents[1]


def test_public_key_seals_and_only_the_private_key_opens(tmp_path, monkeypatch):
    monkeypatch.setattr("core.age_seal.LOGS", tmp_path)
    keys = generate_recipient(tmp_path / "recipient")
    payload = b'[{"UNIQUEID":"throwaway","BINARY_PHENOTYPE":"R"}]'
    blob = seal_to_public(payload, Path(keys["public"]))
    assert open_with_private(blob, Path(keys["private"])) == payload
    other = generate_recipient(tmp_path / "other")
    with pytest.raises(Exception):
        open_with_private(blob, Path(other["private"]))
    salt = b"custodian-salt"
    commitment = write_commitment(tmp_path / "commit.json", payload, salt)
    assert commitment["sha256_salted"] == plaintext_commitment(payload, salt)
    assert salt.hex() not in (tmp_path / "commit.json").read_text()
    throwaway = tmp_path / "old.key"
    throwaway.write_bytes(b"y" * 32)
    record = log_symmetric_key_retirement(throwaway, deleted=False, note="test did not delete")
    assert record["deleted"] is False
    assert throwaway.exists()
    real = ROOT / "data" / "custodian" / "seal.key"
    assert not real.exists()


def test_outer_runner_still_stops_before_a_sealed_read(tmp_path):
    key = tmp_path / "k"
    key.write_bytes(b"z" * 32)
    with pytest.raises(Exception, match="does not evaluate"):
        run_outer(
            custodian_flag=True,
            registered_commit="abc",
            observed_commit="abc",
            fold_id="L4",
            private_key_path=key,
        )
