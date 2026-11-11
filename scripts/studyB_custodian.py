"""Custodian Study B runner. Stage 4 does not point it at a real fold.

The CLI refuses without a confirmed age recipient. The scoring function below
is what the tests call on synthetic arrays. L_k defaults to off.
"""

from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from scripts.custodian_reseal import recipient_or_exit  # noqa: E402


def score_synthetic(y_query, p_reference, p_candidate) -> dict:
    """Brier difference on arrays the caller already holds. No file is opened."""
    import numpy as np

    from eval.metrics import brier

    y = np.asarray(y_query, dtype=float)
    return {
        "delta_brier": float(brier(y, p_reference) - brier(y, p_candidate)),
        "n": int(len(y)),
        "lk_ran": False,
    }


def main() -> None:
    recipient_or_exit(sys.argv)
    print(
        "Refusing: Stage 4 does not run the Study B custodian runner. "
        "L_k is off. seal.key is not read. See scripts/custodian_transition.md.",
        file=sys.stderr,
    )
    raise SystemExit(2)


if __name__ == "__main__":
    main()
