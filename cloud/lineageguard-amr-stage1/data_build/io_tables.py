from __future__ import annotations

from pathlib import Path

import pandas as pd

from core.audit import BANNED_COLUMNS, assert_columns_allowed, assert_table_allowed


def read_table(path: Path | str) -> pd.DataFrame:
    """Read a raw table and drop banned columns before any analysis uses it.

    A source file may contain ANTIBIOGRAM. Opening the file to reach lineage
    is not permission to use that column. The dropped names are stored on
    ``frame.attrs['dropped_banned_columns']``.
    """
    path = Path(path)
    assert_table_allowed(path)
    frame = pd.read_parquet(path)
    if "UNIQUEID" not in frame.columns:
        frame = frame.reset_index()
    if "UNIQUEID" not in frame.columns:
        raise ValueError(f"{path.name} has no UNIQUEID column or index.")
    dropped = [column for column in frame.columns if column in BANNED_COLUMNS]
    if dropped:
        frame = frame.drop(columns=dropped)
        frame.attrs["dropped_banned_columns"] = dropped
    assert_columns_allowed(list(frame.columns), purpose=f"reading {path.name}")
    return frame


def drop_banned_columns(frame: pd.DataFrame) -> pd.DataFrame:
    from core.audit import BANNED_COLUMNS

    keep = [column for column in frame.columns if column not in BANNED_COLUMNS]
    return frame.loc[:, keep].copy()
