"""Rebuild logs/label_access.jsonl so each line carries the previous line's SHA-256.

The original fields are kept. The file is not a sealed store.
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
LOG = ROOT / "logs" / "label_access.jsonl"


def rebuild() -> str:
    raw = LOG.read_text(encoding="utf-8").splitlines()
    prev = "0" * 64
    lines = []
    for line in raw:
        if not line.strip():
            continue
        record = json.loads(line)
        record.pop("prev_sha256", None)
        record["prev_sha256"] = prev
        encoded = json.dumps(record, sort_keys=True, separators=(",", ":"))
        prev = hashlib.sha256(encoded.encode("utf-8")).hexdigest()
        lines.append(encoded)
    LOG.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return hashlib.sha256(LOG.read_bytes()).hexdigest()


if __name__ == "__main__":
    print(rebuild())
