"""Shred data/custodian/seal.key. Refuses to run in Stage 3."""

from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from scripts.custodian_reseal import recipient_or_exit


def main() -> None:
    recipient_or_exit(sys.argv)
    print("Refusing: seal.key is not deleted in Stage 3.", file=sys.stderr)
    raise SystemExit(2)


if __name__ == "__main__":
    main()
