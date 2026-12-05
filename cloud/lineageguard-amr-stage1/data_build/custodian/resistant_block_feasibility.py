"""Custodian-only resistant-block counts.

Stage 2 does not run this script. It would join block ids to sealed labels,
which the development side is not allowed to do. A custodian runs it after
the open decision on feasibility counts (U4) is made.

The entry point refuses to run unless BLOCK_FEASIBILITY_RUN=1 is set in the
environment by that custodian. Even then it requires the private key path
and does not print phenotypes.
"""

from __future__ import annotations

import os
import sys


def main() -> None:
    if os.environ.get("BLOCK_FEASIBILITY_RUN") != "1":
        raise SystemExit(
            "Not run. Resistant-block feasibility counts are a custodian step "
            "and were not executed in Stage 2."
        )
    raise SystemExit(
        "The custodian runner is not implemented past the guard. "
        "Do not point it at sealed labels from the development side."
    )


if __name__ == "__main__":
    sys.exit(main())
