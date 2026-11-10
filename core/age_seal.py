"""Recipient sealing. Developers can encrypt to a public key and cannot decrypt.

The symmetric seal used for the real folds is unchanged. This module is
exercised on throwaway keys only. It does not read or rewrite data/sealed.
"""

from __future__ import annotations

import hashlib
import hmac
import json
import os
from pathlib import Path

from cryptography.hazmat.primitives.asymmetric.x25519 import X25519PrivateKey, X25519PublicKey
from cryptography.hazmat.primitives.hashes import SHA256
from cryptography.hazmat.primitives.kdf.hkdf import HKDF
from cryptography.hazmat.primitives.serialization import Encoding, NoEncryption, PrivateFormat, PublicFormat

from core.hashing import sha256_bytes
from core.paths import LOGS
from core.sealing import decrypt, encrypt
from core.timeutil import now_stamps

MAGIC = b"LGAGE1\0\0"
INFO = b"lineageguard-x25519-v1"


def generate_recipient(directory: Path) -> dict[str, str]:
    """Write a private key and a public key. The public file is what a developer may hold."""
    directory.mkdir(parents=True, exist_ok=True)
    private = X25519PrivateKey.generate()
    private_path = directory / "recipient.key"
    public_path = directory / "recipient.pub"
    private_path.write_bytes(private.private_bytes(Encoding.Raw, PrivateFormat.Raw, NoEncryption()))
    public_path.write_bytes(private.public_key().public_bytes(Encoding.Raw, PublicFormat.Raw))
    os.chmod(private_path, 0o600)
    return {"private": str(private_path), "public": str(public_path)}


def _shared_key(private: X25519PrivateKey, public: X25519PublicKey) -> bytes:
    shared = private.exchange(public)
    return HKDF(algorithm=SHA256(), length=32, salt=b"lineageguard", info=INFO).derive(shared)


def seal_to_public(payload: bytes, public_path: Path) -> bytes:
    """Encrypt to the recipient. The caller's side does not keep a decryption key."""
    recipient = X25519PublicKey.from_public_bytes(public_path.read_bytes())
    ephemeral = X25519PrivateKey.generate()
    key = _shared_key(ephemeral, recipient)
    body = encrypt(payload, key)
    tag = hmac.new(key, body, hashlib.sha256).digest()
    ephemeral_public = ephemeral.public_key().public_bytes(Encoding.Raw, PublicFormat.Raw)
    return MAGIC + ephemeral_public + body + tag


def open_with_private(blob: bytes, private_path: Path) -> bytes:
    if not blob.startswith(MAGIC):
        raise ValueError("Blob is not an LGAGE recipient seal.")
    ephemeral_public = X25519PublicKey.from_public_bytes(blob[len(MAGIC) : len(MAGIC) + 32])
    private = X25519PrivateKey.from_private_bytes(private_path.read_bytes())
    key = _shared_key(private, ephemeral_public)
    body, tag = blob[len(MAGIC) + 32 : -32], blob[-32:]
    if not hmac.compare_digest(hmac.new(key, body, hashlib.sha256).digest(), tag):
        raise ValueError("Recipient seal did not authenticate.")
    return decrypt(body, key)


def plaintext_commitment(payload: bytes, salt: bytes) -> str:
    """Salted SHA-256. The salt stays with the custodian and is not in commit.json."""
    return hashlib.sha256(salt + payload).hexdigest()


def write_commitment(path: Path, payload: bytes, salt: bytes) -> dict:
    digest = plaintext_commitment(payload, salt)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps({"sha256_salted": digest, "nbytes": len(payload)}) + "\n", encoding="utf-8")
    return {"path": str(path), "sha256_salted": digest}


def log_symmetric_key_retirement(path: Path, *, deleted: bool, note: str) -> dict:
    """Append a retirement record. This function does not delete the file."""
    record = {
        "event": "symmetric_key_retirement",
        "path": str(path),
        "existed": path.exists(),
        "deleted": deleted,
        "note": note,
        "sha256_if_present": sha256_bytes(path.read_bytes()) if path.exists() else None,
        **now_stamps(),
    }
    LOGS.mkdir(parents=True, exist_ok=True)
    with (LOGS / "key_retirement.jsonl").open("a", encoding="utf-8") as handle:
        handle.write(json.dumps(record) + "\n")
    return record
