"""Throwaway age round trip. It does not read seal.key or a sealed fold."""

from __future__ import annotations

import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def test_age_round_trip_and_transition_scripts_refuse(tmp_path: Path):
    key = tmp_path / "key.txt"
    subprocess.run(["age-keygen", "-o", str(key)], check=True, capture_output=True, text=True)
    public = next(line.split()[-1] for line in key.read_text().splitlines() if line.startswith("# public key:"))
    assert public.startswith("age1")
    payload = tmp_path / "plain.txt"
    salt = "stage3-throwaway-salt"
    payload.write_text(salt + "\n" + "canary\n", encoding="utf-8")
    cipher = tmp_path / "cipher.age"
    subprocess.run(["age", "-r", public, "-o", str(cipher), str(payload)], check=True, capture_output=True)
    opened = subprocess.run(["age", "-d", "-i", str(key), str(cipher)], check=True, capture_output=True, text=True)
    assert opened.stdout.startswith(salt + "\n")
    for script in ("custodian_reseal.py", "custodian_canary.py", "custodian_shred_seal_key.py"):
        result = subprocess.run(["python3", str(ROOT / "scripts" / script)], capture_output=True, text=True)
        assert result.returncode == 2
        assert "Refusing" in result.stderr
    assert not (ROOT / "data" / "custodian" / "seal.key").exists()
