"""Leave-one-lineage-out source folders and encrypted sealed stores."""

from __future__ import annotations

import json
from pathlib import Path

import pandas as pd

from core.hashing import sha256_file
from core.paths import CUSTODIAN, DERIVED, LOGS, SEALED, assert_development_path
from core.sealing import generate_key, load_key, read_sealed, write_sealed
from core.timeutil import now_stamps

LINEAGES = ("L1", "L2", "L3", "L4")


def write_folds(
    cohort: pd.DataFrame,
    *,
    drug: str,
    key_path: Path | None = None,
    run_l1: bool = True,
) -> dict:
    """Write source tables and sealed label blobs. Does not unseal them."""
    key_path = key_path or (CUSTODIAN / "seal.key")
    if key_path.exists():
        key = load_key(key_path)
    else:
        key = generate_key(key_path)

    held_out = [lineage for lineage in LINEAGES if run_l1 or lineage != "L1"]
    commitments = []
    for lineage in held_out:
        source = cohort[cohort["LINEAGE_CODE"] != lineage].copy()
        sealed_rows = cohort[cohort["LINEAGE_CODE"] == lineage].copy()
        source_dir = DERIVED / "folds" / f"fold_{lineage}" / "source"
        source_dir.mkdir(parents=True, exist_ok=True)
        source_path = source_dir / f"{drug}_labels.parquet"
        source.to_parquet(source_path, index=False)
        # The sealed payload is labels only. It is not written as plaintext.
        payload = sealed_rows.to_json(orient="records").encode("utf-8")
        sealed_path = SEALED / f"fold_{lineage}" / f"{drug}_labels.lgseal"
        meta = write_sealed(sealed_path, payload, key)
        commitment = {
            "drug": drug,
            "held_out_lineage": lineage,
            "source_rows": int(len(source)),
            "sealed_rows": int(len(sealed_rows)),
            "source_sha256": sha256_file(source_path),
            "sealed_sha256": meta["sha256"],
            "sealed_path": str(sealed_path),
            "source_path": str(source_path),
            "block_method": "singleton_pending_vcf_distance",
        }
        commitments.append(commitment)
        (source_dir / f"{drug}_commitment.json").write_text(
            json.dumps({k: v for k, v in commitment.items() if k != "sealed_path"}, indent=2),
            encoding="utf-8",
        )
    return {"drug": drug, "folds": commitments}


def _git_commit() -> str:
    head = Path(__file__).resolve().parents[1] / ".git" / "HEAD"
    try:
        text = head.read_text(encoding="utf-8").strip()
    except OSError:
        return "UNKNOWN"
    if text.startswith("ref:"):
        ref = Path(__file__).resolve().parents[1] / ".git" / text.split()[1]
        try:
            return ref.read_text(encoding="utf-8").strip()
        except OSError:
            return "UNKNOWN"
    return text


def label_access_path() -> Path:
    return LOGS / "label_access.jsonl"


def _last_label_hash() -> str:
    path = label_access_path()
    if not path.is_file():
        return "0" * 64
    last = ""
    for line in path.read_text(encoding="utf-8").splitlines():
        if line.strip():
            last = line
    if not last:
        return "0" * 64
    import hashlib

    return hashlib.sha256(last.encode("utf-8")).hexdigest()


def _log_label_access(fold_id: str, path: Path) -> None:
    """Every label read appends fold, path, time, git commit, and the previous line's SHA-256."""
    import json

    stamps = now_stamps()
    record = {
        "fold": fold_id,
        "git_commit": _git_commit(),
        "ist": stamps["ist"],
        "path": str(path),
        "prev_sha256": _last_label_hash(),
        "utc": stamps["utc"],
    }
    LOGS.mkdir(parents=True, exist_ok=True)
    line = json.dumps(record, sort_keys=True, separators=(",", ":"))
    with label_access_path().open("a", encoding="utf-8") as handle:
        handle.write(line + "\n")


def load_source(drug: str, held_out_lineage: str) -> pd.DataFrame:
    if held_out_lineage == "L1":
        raise PermissionError("The fold_L1 source is not label-used.")
    path = DERIVED / "folds" / f"fold_{held_out_lineage}" / "source" / f"{drug}_labels.parquet"
    assert_development_path(path)
    _log_label_access(held_out_lineage, path)
    frame = pd.read_parquet(path)
    if (frame["LINEAGE_CODE"] == held_out_lineage).any():
        raise RuntimeError(
            f"Source fold {held_out_lineage} contains its held-out lineage. The fold is invalid."
        )
    return frame


def load_sealed_labels(
    drug: str,
    held_out_lineage: str,
    key: bytes | None = None,
    *,
    identity_path: Path | None = None,
) -> pd.DataFrame:
    """Decrypt sealed labels.

    The age2 path takes an identity file supplied at runtime. The symmetric
    path remains for throwaway LGSEAL1 tests and still requires unseal.
    """
    if identity_path is not None:
        if key is not None:
            raise ValueError("Pass an age identity or a symmetric key, not both.")
        from data_build.age_labels import load_age2_frame

        return load_age2_frame(drug, held_out_lineage, identity_path)
    if key is None:
        raise PermissionError("Sealed labels require an age identity or a symmetric key.")
    path = SEALED / f"fold_{held_out_lineage}" / f"{drug}_labels.lgseal"
    raw = read_sealed(path, fold_id=held_out_lineage, key=key)
    return pd.read_json(raw.decode("utf-8"))
