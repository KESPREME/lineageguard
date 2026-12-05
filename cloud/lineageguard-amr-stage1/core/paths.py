from __future__ import annotations

from pathlib import Path

from core.errors import SealedPathError

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
DERIVED = ROOT / "data" / "derived"
SEALED = ROOT / "data" / "sealed"
CUSTODIAN = ROOT / "data" / "custodian"
OUTPUTS = ROOT / "outputs" / "stage1"
LOGS = ROOT / "logs"
MANIFESTS = ROOT / "manifests"

_FORBIDDEN_PARTS = {"sealed", "custodian"}


def assert_development_path(path: Path | str) -> Path:
    """Development code may read source folds only."""
    resolved = Path(path)
    parts = {part.lower() for part in resolved.parts}
    name = resolved.name.lower()
    if parts & _FORBIDDEN_PARTS or name.startswith("sealed") or "sealed_" in name:
        raise SealedPathError(
            f"Development entry point refused a sealed or custodian path: {resolved}"
        )
    text = resolved.as_posix().lower()
    if "/sealed" in text or "/custodian" in text:
        raise SealedPathError(
            f"Development entry point refused a sealed or custodian path: {resolved}"
        )
    return resolved


def ensure_dirs() -> None:
    for path in (RAW, DERIVED, SEALED, CUSTODIAN, OUTPUTS, LOGS, MANIFESTS):
        path.mkdir(parents=True, exist_ok=True)
