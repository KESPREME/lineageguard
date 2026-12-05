"""Resolve an age identity supplied at runtime. The path is never a repo file."""

from __future__ import annotations

import os
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
IDENTITY_ENV = "LINEAGEGUARD_AGE_IDENTITY"


def resolve_identity(path: str | Path | None) -> Path:
    raw = path if path not in (None, "") else os.environ.get(IDENTITY_ENV)
    if not raw:
        raise PermissionError(
            "An age identity is required via --identity or LINEAGEGUARD_AGE_IDENTITY."
        )
    identity = Path(raw).expanduser().resolve()
    if not identity.is_file():
        raise PermissionError("The age identity path is not a file.")
    root = ROOT.resolve()
    if identity == root or root in identity.parents:
        raise PermissionError("The age identity must not be stored inside the repository.")
    if identity.name == "seal.key":
        raise PermissionError("The symmetric seal key is not an age identity.")
    return identity
