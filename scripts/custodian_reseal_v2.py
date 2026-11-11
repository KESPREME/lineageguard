"""Step 1 of the custodian transition: re-seal only.

Decrypt each LGSEAL1 outer-fold ciphertext with data/custodian/seal.key,
hash the plaintext bytes, and encrypt those bytes to the single age
recipient in config/custodian_recipient.txt. The old ciphertexts and the
symmetric key stay in place. Plaintext is not printed.
"""

from __future__ import annotations

import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from core.hashing import sha256_bytes, sha256_file  # noqa: E402
from core.sealing import decrypt, load_key  # noqa: E402
from core.timeutil import now_stamps  # noqa: E402

RECIPIENT_PATH = ROOT / "config" / "custodian_recipient.txt"
KEY_PATH = ROOT / "data" / "custodian" / "seal.key"
MANIFEST_PATH = ROOT / "data" / "custodian" / "reseal_manifest.json"
CANARY_PATH = ROOT / "data" / "custodian" / "canary.age"
SEALED_ROOT = ROOT / "data" / "sealed"


def _recipient() -> str:
    if "--i-have-custodian-confirmation" not in sys.argv:
        print("Refusing: custodian confirmation flag is missing.", file=sys.stderr)
        raise SystemExit(2)
    if not RECIPIENT_PATH.is_file():
        print("Refusing: config/custodian_recipient.txt is missing.", file=sys.stderr)
        raise SystemExit(2)
    text = RECIPIENT_PATH.read_text(encoding="utf-8").strip()
    if not text.startswith("age1") or "\n" in text:
        print("Refusing: recipient file is not a single age1 recipient.", file=sys.stderr)
        raise SystemExit(2)
    return text


def _wipe(path: Path) -> None:
    if not path.exists():
        return
    size = path.stat().st_size
    with path.open("r+b") as handle:
        handle.write(b"\x00" * size)
        handle.flush()
        os.fsync(handle.fileno())
    subprocess.run(["shred", "-u", "-n", "1", "--", str(path)], check=False, capture_output=True)
    if path.exists():
        path.unlink()


def _zero(buf: bytearray) -> None:
    for index in range(len(buf)):
        buf[index] = 0


def _age_encrypt(recipient: str, payload: bytes, dest: Path) -> None:
    if dest.exists():
        dest.unlink()
    proc = subprocess.run(
        ["age", "-r", recipient, "-o", str(dest)],
        input=payload,
        capture_output=True,
        check=False,
    )
    if proc.returncode != 0 or not dest.is_file():
        if dest.exists():
            dest.unlink()
        detail = proc.stderr.decode("utf-8", errors="replace")[:300]
        raise RuntimeError(f"age encrypt failed for {dest.name}: {detail}")
    try:
        _require_one_recipient(dest)
    except Exception:
        dest.unlink(missing_ok=True)
        raise


def _require_one_recipient(path: Path) -> None:
    stanzas = 0
    with path.open("rb") as handle:
        if handle.readline() != b"age-encryption.org/v1\n":
            raise RuntimeError(f"{path.name} is not an age v1 file")
        while True:
            line = handle.readline()
            if line.startswith(b"-> "):
                stanzas += 1
                if not line.startswith(b"-> X25519 "):
                    raise RuntimeError(f"{path.name} has a non-recipient stanza")
            elif line in (b"---\n", b"---"):
                break
            elif line == b"":
                raise RuntimeError(f"{path.name} header is truncated")
    if stanzas != 1:
        raise RuntimeError(f"{path.name} has {stanzas} recipients")


def _artifacts() -> list[Path]:
    found = sorted(SEALED_ROOT.glob("fold_*/[A-Z]*_labels.lgseal"))
    if len(found) != 8:
        raise RuntimeError(f"expected 8 sealed artifacts, found {len(found)}")
    return found


def main() -> None:
    recipient = _recipient()
    if not KEY_PATH.is_file() or KEY_PATH.stat().st_size != 32:
        raise SystemExit("Refusing: data/custodian/seal.key is not a 32-byte file.")
    before = KEY_PATH.stat()
    key_bytes = load_key(KEY_PATH)
    created: list[Path] = []
    plain_path: Path | None = None
    try:
        canary = bytearray(os.urandom(16))
        canary_hash = sha256_bytes(bytes(canary))
        canary_size = len(canary)
        _age_encrypt(recipient, bytes(canary), CANARY_PATH)
        created.append(CANARY_PATH)
        _zero(canary)

        rows = []
        work = Path(tempfile.mkdtemp(prefix="reseal-v2-", dir="/tmp"))
        os.chmod(work, 0o700)
        plain_path = work / "plain.bin"
        for source in _artifacts():
            blob = source.read_bytes()
            old_hash = sha256_bytes(blob)
            plain = bytearray(decrypt(blob, key_bytes))
            plain_hash = sha256_bytes(bytes(plain))
            plain_size = len(plain)
            starts_parquet = bytes(plain[:4]) == b"PAR1"
            plain_path.write_bytes(bytes(plain))
            os.chmod(plain_path, 0o600)
            _zero(plain)
            dest = source.with_name(source.name + ".age2")
            _age_encrypt(recipient, plain_path.read_bytes(), dest)
            _wipe(plain_path)
            created.append(dest)
            rows.append(
                {
                    "path": str(source.relative_to(ROOT)),
                    "new_path": str(dest.relative_to(ROOT)),
                    "old_ciphertext_sha256": old_hash,
                    "new_ciphertext_sha256": sha256_file(dest),
                    "plaintext_sha256": plain_hash,
                    "plaintext_nbytes": plain_size,
                    "old_ciphertext_nbytes": len(blob),
                    "new_ciphertext_nbytes": dest.stat().st_size,
                    "plaintext_parquet_magic": starts_parquet,
                }
            )
            if sha256_file(source) != old_hash:
                raise RuntimeError(f"old ciphertext changed: {source.name}")
        _wipe(plain_path)
        work.rmdir()
        plain_path = None
    except Exception:
        if plain_path is not None:
            _wipe(plain_path)
        for path in created:
            if path.exists() and path.resolve() != KEY_PATH.resolve():
                path.unlink()
        raise

    after = KEY_PATH.stat()
    if after.st_size != 32 or after.st_ino != before.st_ino:
        raise SystemExit("seal.key changed during re-seal; refusing to write the manifest.")
    manifest = {
        "step": "reseal-v2-step-1",
        "round_trip_decrypt": "UNVERIFIED",
        "stamps": now_stamps(),
        "age_version": subprocess.run(["age", "--version"], capture_output=True, text=True, check=True).stdout.strip(),
        "recipient_sha256": sha256_bytes(recipient.encode("utf-8")),
        "recipient_file": "config/custodian_recipient.txt",
        "old_key": {
            "path": "data/custodian/seal.key",
            "nbytes": 32,
            "format": "LGSEAL1",
            "deleted": False,
            "sha256_recorded": False,
        },
        "canary": {
            "path": "data/custodian/canary.age",
            "ciphertext_sha256": sha256_file(CANARY_PATH),
            "canary_sha256": canary_hash,
            "canary_nbytes": canary_size,
        },
        "artifacts": rows,
    }
    MANIFEST_PATH.write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(f"wrote {len(rows)} age ciphertexts and {MANIFEST_PATH.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
