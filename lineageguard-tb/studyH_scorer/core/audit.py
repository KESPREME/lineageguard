from __future__ import annotations

from pathlib import Path

BANNED_TABLES = {"PREDICTIONS", "EFFECTS"}
BANNED_COLUMNS = {
    "WGS_PREDICTION_STRING",
    "ANTIBIOGRAM",
    "PREDICTION",
    "CATALOGUE_VALUES",
    "PREDICTION_VALUES",
}


def table_name(path: Path | str) -> str:
    name = Path(path).name
    for suffix in (".parquet", ".csv", ".csv.gz", ".tsv", ".tsv.gz"):
        if name.endswith(suffix):
            name = name[: -len(suffix)]
            break
    return name.upper()


def assert_table_allowed(path: Path | str) -> None:
    from core.errors import BannedInputError

    if table_name(path) in BANNED_TABLES:
        raise BannedInputError(
            f"{Path(path).name} is catalogue-derived and is banned as a label, feature, or prompt input."
        )


def assert_columns_allowed(columns: list[str] | tuple[str, ...], *, purpose: str) -> None:
    from core.errors import BannedInputError

    found = sorted(set(columns) & BANNED_COLUMNS)
    if found:
        raise BannedInputError(
            f"Banned columns {found} cannot be used for {purpose}."
        )


def scan_directory_for_ids(directory: Path, identifiers: set[str]) -> list[str]:
    """Return identifiers that appear as substrings in files under directory."""
    if not identifiers or not directory.exists():
        return []
    hits: list[str] = []
    needles = [item for item in identifiers if item]
    for path in directory.rglob("*"):
        if not path.is_file():
            continue
        if path.suffix in {".parquet", ".gz", ".feather"}:
            # Row-level scan of binary files is done by the fold builder, not here.
            continue
        text = path.read_text(encoding="utf-8", errors="ignore")
        for needle in needles:
            if needle in text:
                hits.append(f"{path.name}:{needle}")
    return hits
