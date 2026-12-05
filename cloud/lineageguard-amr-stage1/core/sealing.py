from __future__ import annotations

import contextvars
import hashlib
import hmac
import json
import os
from pathlib import Path

from core.hashing import sha256_bytes
from core.paths import LOGS
from core.timeutil import now_stamps

MAGIC = b"LGSEAL1"
_TOKEN: contextvars.ContextVar[dict | None] = contextvars.ContextVar("lg_unseal", default=None)


def generate_key(path: Path) -> bytes:
    path.parent.mkdir(parents=True, exist_ok=True)
    key = os.urandom(32)
    path.write_bytes(key)
    try:
        os.chmod(path, 0o600)
    except OSError:
        pass
    return key


def load_key(path: Path) -> bytes:
    key = path.read_bytes()
    if len(key) < 32:
        raise ValueError("Seal key is shorter than 32 bytes.")
    return key[:32]


def _keystream(key: bytes, nonce: bytes, nbytes: int) -> bytes:
    output = bytearray()
    counter = 0
    while len(output) < nbytes:
        block = hmac.new(key, nonce + counter.to_bytes(8, "big"), hashlib.sha256).digest()
        output.extend(block)
        counter += 1
    return bytes(output[:nbytes])


def encrypt(payload: bytes, key: bytes) -> bytes:
    nonce = os.urandom(16)
    stream = _keystream(key, nonce, len(payload))
    cipher = bytes(a ^ b for a, b in zip(payload, stream))
    return MAGIC + nonce + cipher


def decrypt(blob: bytes, key: bytes) -> bytes:
    if not blob.startswith(MAGIC):
        raise ValueError("Sealed blob is missing the LGSEAL1 header.")
    nonce = blob[len(MAGIC) : len(MAGIC) + 16]
    cipher = blob[len(MAGIC) + 16 :]
    stream = _keystream(key, nonce, len(cipher))
    return bytes(a ^ b for a, b in zip(cipher, stream))


def write_sealed(path: Path, payload: bytes, key: bytes) -> dict[str, str]:
    """Encrypt with a nonce derived from the key and the payload.

    The ciphertext hash is then stable for a given key and plaintext. A random
    nonce would change the published commitment every time the same labels
    were sealed.
    """
    path.parent.mkdir(parents=True, exist_ok=True)
    nonce = hmac.new(key, payload, hashlib.sha256).digest()[:16]
    stream = _keystream(key, nonce, len(payload))
    cipher = bytes(a ^ b for a, b in zip(payload, stream))
    blob = MAGIC + nonce + cipher
    path.write_bytes(blob)
    return {"path": str(path), "sha256": sha256_bytes(blob), "nbytes": str(len(blob))}


def unseal(*, fold_id: str, reason: str, actor: str, key_path: Path) -> dict:
    """Log an unseal and arm this process to decrypt that fold.

    Stage 1 development entry points must not call this.
    """
    record = {
        "event": "unseal",
        "fold_id": fold_id,
        "reason": reason,
        "actor": actor,
        "key_path": str(key_path),
        **now_stamps(),
    }
    LOGS.mkdir(parents=True, exist_ok=True)
    with (LOGS / "unseal.jsonl").open("a", encoding="utf-8") as handle:
        handle.write(json.dumps(record) + "\n")
    _TOKEN.set(record)
    return record


def current_token() -> dict | None:
    return _TOKEN.get()


def clear_token() -> None:
    _TOKEN.set(None)


def read_sealed(path: Path, *, fold_id: str, key: bytes) -> bytes:
    from core.errors import UnsealRequired

    token = _TOKEN.get()
    if token is None or token.get("fold_id") != fold_id:
        raise UnsealRequired(
            f"Loading sealed fold {fold_id} requires an explicit logged unseal call."
        )
    return decrypt(path.read_bytes(), key)
