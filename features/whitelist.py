"""Columns that may travel from the WHO workbook into a pack or a prompt.

The graded list also contains lineage counts and SOLO performance statistics.
Those are computed on datasets that include this cohort's labels. They are
not pack fields.
"""

from __future__ import annotations

import re
from typing import Iterable

# Workbook headers the catalogue loader may read. Additional-rule *outputs*
# (grade after the rules, protection, aggregate names) are pack fields, not
# these headers.
ALLOWED_WHO_COLUMNS = (
    "drug",
    "Gene",
    "variant",
    "effect",
    "tier",
    "genomic position",
    "FINAL CONFIDENCE GRADING",
    # Used only to reconstruct a 2nd-edition grade. It is not copied into the pack.
    "Changes vs 2nd Edition",
)

_FORBIDDEN = re.compile(
    r"("
    r"lineage_|"
    r"SOLO_|"
    r"^Sens|"
    r"^Spec|"
    r"PPV|"
    r"OR_SOLO|"
    r"^present_|"
    r"^absent_|"
    r"(^|_)count($|_)|"
    r"Den$|"
    r"Frequency"
    r")",
    re.IGNORECASE,
)


def is_forbidden_name(name: str) -> bool:
    return _FORBIDDEN.search(str(name)) is not None


def forbidden_names(names: Iterable[str]) -> list[str]:
    return sorted({str(name) for name in names if is_forbidden_name(name)})


def assert_names_allowed(names: Iterable[str], *, where: str) -> None:
    found = forbidden_names(names)
    if found:
        raise ValueError(f"{where} contains forbidden WHO columns: {found}")


def pack_key_names(pack: list[dict] | dict) -> list[str]:
    """Top-level keys. Nested stratum maps use S1, S2, … and are not WHO columns."""
    if isinstance(pack, dict):
        return list(pack.keys())
    keys: set[str] = set()
    for row in pack:
        keys.update(row.keys())
    return sorted(keys)
