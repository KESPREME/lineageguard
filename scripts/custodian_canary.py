"""Throwaway age round trip. Refuses without a confirmed recipient. Does not touch seal.key."""

from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from scripts.custodian_reseal import recipient_or_exit


def main() -> None:
    recipient_or_exit(sys.argv)
    print(
        "Refusing: the canary is not run from Stage 3. "
        "A developer runs it only after the recipient file is confirmed.",
        file=sys.stderr,
    )
    raise SystemExit(2)


if __name__ == "__main__":
    main()
