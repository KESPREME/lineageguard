"""Re-seal the real folds to a standard age recipient. Refuses to run in Stage 3.

Do not execute this script until a custodian has consented and the recipient
in config/custodian_recipient.txt has been checked out of band.
"""

from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def recipient_or_exit(argv: list[str]) -> str:
    path = ROOT / "config" / "custodian_recipient.txt"
    if "--i-have-custodian-confirmation" not in argv:
        print("Refusing: pass --i-have-custodian-confirmation after an out-of-band check.", file=sys.stderr)
        raise SystemExit(2)
    if not path.is_file():
        print("Refusing: config/custodian_recipient.txt is missing.", file=sys.stderr)
        raise SystemExit(2)
    text = path.read_text(encoding="utf-8").strip()
    if not text.startswith("age1") or "\n" in text:
        print("Refusing: the recipient file must hold one age1 public key.", file=sys.stderr)
        raise SystemExit(2)
    return text


def main() -> None:
    recipient_or_exit(sys.argv)
    print(
        "Refusing: Stage 3 does not re-seal the real folds. "
        "seal.key is not deleted. See scripts/custodian_transition.md.",
        file=sys.stderr,
    )
    raise SystemExit(2)


if __name__ == "__main__":
    main()
