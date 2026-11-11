"""Decrypt an age2 ciphertext with a runtime identity. Plaintext is not written."""

from __future__ import annotations

import io
import subprocess
from pathlib import Path

import pandas as pd

from core.age_identity import resolve_identity
from core.paths import SEALED


def decrypt_age_file(ciphertext: Path, identity: Path) -> bytes:
    proc = subprocess.run(
        ["age", "-d", "-i", str(identity), str(ciphertext)],
        capture_output=True,
        check=False,
    )
    if proc.returncode != 0 or not proc.stdout:
        detail = proc.stderr.decode("utf-8", errors="replace")[:200]
        raise RuntimeError(f"age decrypt failed for {ciphertext.name}: {detail}")
    payload = bytearray(proc.stdout)
    proc.stdout = b""
    return bytes(payload)


def load_age2_frame(drug: str, held_out_lineage: str, identity_path: str | Path) -> pd.DataFrame:
    identity = resolve_identity(identity_path)
    path = SEALED / f"fold_{held_out_lineage}" / f"{drug}_labels.lgseal.age2"
    if not path.is_file():
        raise FileNotFoundError(f"Missing age ciphertext for fold {held_out_lineage} {drug}.")
    raw = bytearray(decrypt_age_file(path, identity))
    try:
        try:
            frame = pd.read_json(io.BytesIO(bytes(raw)))
        except Exception:
            raise RuntimeError("Sealed payload was not a JSON table.") from None
    finally:
        for index in range(len(raw)):
            raw[index] = 0
    return frame
