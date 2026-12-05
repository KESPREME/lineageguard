"""Custodian Study A runner.

Decrypts the age2 outer labels with an identity supplied at runtime and
writes descriptive theta, TOST and safety co-primaries. It does not write
per-isolate labels. This module is not invoked by the development tests on
the real folds.
"""

from __future__ import annotations

import argparse
import io
import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from core.age_identity import resolve_identity  # noqa: E402
from core.hashing import sha256_bytes, sha256_file  # noqa: E402
from core.paths import SEALED  # noqa: E402
from data_build.age_labels import decrypt_age_file  # noqa: E402
from eval.study_a import descriptive_study_a, write_aggregate  # noqa: E402

DRUGS = ("RIF", "INH")
LINEAGES = ("L1", "L2", "L3", "L4")
MANIFEST = ROOT / "data" / "custodian" / "reseal_manifest.json"
VETO = ROOT / "outputs" / "stage3" / "veto.json"
DECISIONS = ROOT / "config" / "open_decisions.yaml"


def _registered_commit(expected: str) -> None:
    if not expected:
        raise SystemExit("Refusing: --registered-commit is required.")
    git_dir = ROOT / ".git"
    if git_dir.exists():
        observed = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip()
        if observed != expected:
            raise SystemExit("Refusing: the registered commit is not HEAD.")
        return
    sidecar = ROOT / "BUNDLE_COMMIT.txt"
    if sidecar.is_file() and sidecar.read_text(encoding="utf-8").strip() == expected:
        return
    raise SystemExit("Refusing: the registered commit cannot be confirmed.")


def _outside_repo(path: Path) -> None:
    resolved = path.resolve()
    root = ROOT.resolve()
    if resolved == root or root in resolved.parents:
        raise SystemExit("Refusing: that path is inside the repository.")


def _veto(drug: str) -> tuple[bool, float]:
    if not VETO.is_file():
        return False, float("nan")
    payload = json.loads(VETO.read_text(encoding="utf-8"))
    common = payload["drugs"][drug]["common_space"]
    return bool(common["hypothesis_tested"]), float(common["delta"])


def _margins() -> tuple[float, float]:
    import yaml

    decisions = yaml.safe_load(DECISIONS.read_text(encoding="utf-8"))
    margins = decisions["margins"]
    return float(margins["m_se"]), float(margins["m_sp"])


def _manifest_row(drug: str, lineage: str) -> dict:
    manifest = json.loads(MANIFEST.read_text(encoding="utf-8"))
    target = f"data/sealed/fold_{lineage}/{drug}_labels.lgseal.age2"
    for row in manifest["artifacts"]:
        if row["new_path"] == target:
            return row
    raise SystemExit(f"Refusing: {target} is not in the re-seal manifest.")


def _load_one(drug: str, lineage: str, identity: Path):
    import pandas as pd

    row = _manifest_row(drug, lineage)
    path = SEALED / f"fold_{lineage}" / f"{drug}_labels.lgseal.age2"
    ciphertext = path.read_bytes()
    if sha256_bytes(ciphertext) != row["new_ciphertext_sha256"]:
        raise SystemExit(f"Refusing: ciphertext hash mismatch for {path.name}.")
    raw = bytearray(decrypt_age_file(path, identity))
    try:
        if sha256_bytes(bytes(raw)) != row["plaintext_sha256"] or len(raw) != row["plaintext_nbytes"]:
            raise SystemExit(f"Refusing: plaintext hash mismatch for {path.name}.")
        try:
            frame = pd.read_json(io.BytesIO(bytes(raw)))
        except Exception:
            raise SystemExit(f"Refusing: {path.name} did not decrypt to a JSON table.") from None
    finally:
        for index in range(len(raw)):
            raw[index] = 0
    return frame


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description="Custodian Study A descriptive aggregates.")
    parser.add_argument("--identity", default=None)
    parser.add_argument("--registered-commit", required=True)
    parser.add_argument("--predictions", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--n-replicates", type=int, default=2000)
    args = parser.parse_args(argv)
    _registered_commit(args.registered_commit)
    identity = resolve_identity(args.identity)
    predictions_path = Path(args.predictions)
    output_path = Path(args.output)
    if not predictions_path.is_file():
        raise SystemExit("Refusing: the predictions file is missing.")
    _outside_repo(predictions_path)
    _outside_repo(output_path)
    predictions = json.loads(predictions_path.read_text(encoding="utf-8"))
    m_se, m_sp = _margins()
    reports = []
    for drug in DRUGS:
        rows = [row for row in predictions["rows"] if row["drug"] == drug]
        if not rows:
            raise SystemExit(f"Refusing: predictions for {drug} are missing.")
        frames = [_load_one(drug, lineage, identity) for lineage in LINEAGES]
        import pandas as pd

        labels = pd.concat(frames, ignore_index=True)
        tested, delta = _veto(drug)
        reports.append(
            descriptive_study_a(
                labels,
                rows,
                drug=drug,
                delta=delta,
                m_se=m_se,
                m_sp=m_sp,
                hypothesis_tested=tested,
                n_replicates=args.n_replicates,
            )
        )
    payload = {
        "study": "A",
        "kind": "descriptive_outer_aggregates",
        "hypothesis_family": "not_tested_AP4_insufficient_headroom",
        "drugs": reports,
        "per_isolate_written": False,
        "predictions_sha256": sha256_file(predictions_path),
    }
    write_aggregate(output_path, payload)


if __name__ == "__main__":
    main()
