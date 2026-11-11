"""Build the Freeze-1-rc2 manifest. Does not read seal.key and does not decrypt."""

from __future__ import annotations

import hashlib
import json
import os
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _chain_ok(path: Path) -> dict:
    previous = "0" * 64
    lines = [line for line in path.read_text(encoding="utf-8").splitlines() if line.strip()]
    for index, line in enumerate(lines):
        record = json.loads(line)
        if record.get("prev_sha256") != previous:
            raise SystemExit(f"Label-access hash chain broke at line {index}.")
        previous = hashlib.sha256(line.encode("utf-8")).hexdigest()
    return {"lines": len(lines), "final_line_sha256": previous, "file_sha256": sha256_file(path)}


def main() -> None:
    method = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip()
    files = {}
    named = [
        "docs/protocol/LineageGuard_Protocol_v2.md",
        "AMENDMENTS.md",
        "config/open_decisions.yaml",
        "config/grok_editor_freeze.yaml",
        "config/studyB.yaml",
        "config/studyB_seeds.yaml",
        "config/prompts/system.txt",
        "config/prompts/task_template.txt",
        "config/prompts/x1_task.txt",
        "outputs/stage4/prompt_manifest.json",
        "outputs/stage4/chunk_tokens.json",
        "outputs/stage3/veto.json",
    ]
    for relative in named:
        path = ROOT / relative
        files[relative] = {"sha256": sha256_file(path), "bytes": path.stat().st_size}
    prompt_dir = ROOT / "outputs" / "stage4" / "prompts"
    for path in sorted(prompt_dir.glob("*.txt")):
        relative = str(path.relative_to(ROOT))
        files[relative] = {"sha256": sha256_file(path), "bytes": path.stat().st_size}
    sealed = {}
    for path in sorted((ROOT / "data" / "sealed").glob("fold_*/**/*.lgseal")):
        sealed[str(path.relative_to(ROOT))] = {"sha256": sha256_file(path), "bytes": path.stat().st_size}
    key = ROOT / "data" / "custodian" / "seal.key"
    stat = os.stat(key)
    existence = {
        "path": "data/custodian/seal.key",
        "bytes": stat.st_size,
        "mtime_unix": stat.st_mtime,
        "contents_read": False,
    }
    if existence["bytes"] != 32:
        raise SystemExit("seal.key is not 32 bytes. Stopping.")
    log = ROOT / "logs" / "label_access.jsonl"
    manifest = {
        "status": "RELEASE_CANDIDATE — not Freeze 1",
        "tag": "freeze1-rc2",
        "method_commit": method,
        "tag_commit": None,
        "editor": "Grok 4.7",
        "training_cutoff": "UNVERIFIED",
        "open_weights_editor": False,
        "note": "The annotated tag points at the commit that adds this manifest. Freeze 1 final still needs a custodian recipient and re-seal, guide sign-off, and a registry choice. This manifest does not re-seal and does not delete seal.key. No Study B number is in this commit.",
        "not_freeze_1_because": [
            "custodian recipient is null and the real folds are not re-sealed",
            "guide sign-off on margins, AP-2, AP-3, AP-4, AP-11 and AP-12 is pending",
            "registry choice is null",
            "the editor training cut-off is UNVERIFIED",
        ],
        "files": files,
        "sealed_ciphertext_sha256": sealed,
        "seal_key_existence": existence,
        "label_access_hash_chain": _chain_ok(log),
    }
    path = ROOT / "manifests" / "freeze1_rc2_manifest.json"
    path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print(path)


if __name__ == "__main__":
    main()
