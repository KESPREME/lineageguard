"""Custodian outer runner.

Stage 1 does not score sealed lineages. The function checks the custodian
flag and the registered commit, then raises Stage1Boundary before any read.
"""

from __future__ import annotations

from pathlib import Path

from core.errors import Stage1Boundary


def run_outer(
    *,
    custodian_flag: bool,
    registered_commit: str | None,
    observed_commit: str | None,
    fold_id: str,
    private_key_path: Path | None = None,
) -> None:
    if not custodian_flag:
        raise PermissionError("The outer runner requires an explicit custodian flag.")
    if not registered_commit or registered_commit != observed_commit:
        raise PermissionError("The outer runner requires the registered commit hash.")
    if private_key_path is None or not Path(private_key_path).is_file():
        raise PermissionError("The outer runner requires the custodian private key path.")
    raise Stage1Boundary(
        f"Stage 1 does not evaluate sealed fold {fold_id}. "
        "Outer evaluation waits until Freeze 2 and a custodian run of a later stage."
    )
