"""Hash-check the pinned Phi-4-mini files and, if memory allows, one synthetic call.

A CRyPTIC pack is refused. The gated Llama replicate is not downloaded.
"""

from __future__ import annotations

import hashlib
import json
import os
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
MODEL_DIR = ROOT / "models" / "phi4-mini"
PINNED = {
    "model-00001-of-00002.safetensors": (
        "bc703090b63eda16f639fa4de7ac54635c23105ab1da2f6ec4d3403151d38ee6",
        4903637712,
    ),
    "model-00002-of-00002.safetensors": (
        "7ff79b9d2d31076bac2663393451f6530f4fc8ca49b09002116c92c373dba983",
        2768428504,
    ),
    "tokenizer.json": (
        "382cc235b56c725945e149cc25f191da667c836655efd0857b004320e90e91ea",
        15524095,
    ),
}


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def memory_report() -> dict:
    info = {}
    for line in Path("/proc/meminfo").read_text().splitlines():
        key, _, rest = line.partition(":")
        if key in {"MemTotal", "MemAvailable", "MemFree"}:
            info[key] = int(rest.strip().split()[0]) * 1024
    vm = {}
    for line in Path("/proc/vmstat").read_text().splitlines():
        name, _, value = line.partition(" ")
        if name in {"balloon_inflate", "balloon_deflate"}:
            vm[name] = int(value)
    balloon_pages = vm.get("balloon_inflate", 0) - vm.get("balloon_deflate", 0)
    return {
        "mem_available_bytes": info.get("MemAvailable"),
        "mem_total_bytes": info.get("MemTotal"),
        "balloon_bytes": balloon_pages * 4096,
        "free_at_least_12gb": info.get("MemAvailable", 0) >= 12 * (1024 ** 3),
    }


def main() -> None:
    os.environ["HF_HUB_OFFLINE"] = "1"
    os.environ["TRANSFORMERS_OFFLINE"] = "1"
    hashes = {}
    for name, (expected, size) in PINNED.items():
        path = MODEL_DIR / name
        if not path.is_file():
            raise SystemExit(f"missing {name}")
        if path.stat().st_size != size:
            raise SystemExit(f"{name} is {path.stat().st_size} bytes, pin says {size}")
        observed = sha256_file(path)
        if observed != expected:
            raise SystemExit(f"hash mismatch {name}")
        hashes[name] = observed
    for path in sorted(MODEL_DIR.iterdir()):
        if path.is_file() and path.name not in hashes:
            hashes[path.name] = sha256_file(path)
    memory = memory_report()
    report = {
        "sealed_files_opened": False,
        "pack": "synthetic",
        "cryptic_pack_sent": False,
        "llama_downloaded": False,
        "file_sha256": hashes,
        "memory": memory,
        "trust_remote_code": False,
    }
    out = ROOT / "outputs" / "stage3" / "llm_smoke.json"
    if not memory["free_at_least_12gb"]:
        report["status"] = "skipped"
        report["reason"] = "MemAvailable is below 12 GiB. The weights were hash-checked and were not loaded."
        out.write_text(json.dumps(report, indent=2) + "\n")
        print(out)
        return
    # The load path is intentionally unused when memory is short. It stays here
    # so a later machine with 12 GiB free can run the same script.
    from editors.llm_backend.local_hf import LocalHFBackend, assert_pack_is_synthetic

    pack = [{
        "block_id": "SYN-1",
        "protected": False,
        "grade_after_rules": ["4"],
        "allowed_multipliers": [1, 0.75, 0.5, 0],
        "synthetic": True,
        "consequence": ["synonymous"],
    }]
    assert_pack_is_synthetic(pack)
    backend = LocalHFBackend(MODEL_DIR)
    started = time.process_time()
    text = backend.propose_edits(
        "Synthetic pack only. Return {\"edits\": []}.",
        model_cfg={"synthetic": True, "system": "Return JSON only.", "max_new_tokens": 64},
    )
    report["status"] = "ran"
    report["response_preview"] = text[:500]
    report["call"] = backend.last_record
    report["cpu_seconds_including_load"] = time.process_time() - started
    out.write_text(json.dumps(report, indent=2) + "\n")
    print(out)


if __name__ == "__main__":
    main()
