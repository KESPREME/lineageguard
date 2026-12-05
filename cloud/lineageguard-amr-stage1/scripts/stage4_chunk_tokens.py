"""Per-chunk prompt tokens. Source-side packs, no model call, no sealed read.

The chat template is the one in the pinned tokenizer_config.json:
<|system|>...<|end|><|user|>...<|end|><|assistant|>
"""

from __future__ import annotations

import hashlib
import json
import os
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
os.environ["HF_HUB_OFFLINE"] = "1"
os.environ["TRANSFORMERS_OFFLINE"] = "1"

from core.config import study_config  # noqa: E402
from core.hashing import sha256_file, sha256_json  # noqa: E402
from core.timeutil import now_stamps  # noqa: E402
from editors.llm_editor import render_prompt  # noqa: E402
from features.llm_pack import llm_pack  # noqa: E402
from features.pack import editor_pack, source_statistics  # noqa: E402
from scripts.stage2_pilot import _fit  # noqa: E402
from scripts.stage3_pilot import prepare_drug  # noqa: E402

TOKENIZER_JSON = ROOT / "models" / "phi4-mini" / "tokenizer.json"
PIN = "382cc235b56c725945e149cc25f191da667c836655efd0857b004320e90e91ea"
CHUNK = 20
CAP = 16384


def _chat(system: str, user: str) -> str:
    return f"<|system|>{system}<|end|><|user|>{user}<|end|><|assistant|>"


def _chunks(rows: list[dict]) -> list[list[dict]]:
    ordered = sorted(rows, key=lambda row: ((row["members"][0]["gene"] if row["members"] else ""), row["block_id"]))
    return [ordered[start : start + CHUNK] for start in range(0, len(ordered), CHUNK)] or [[]]


def main() -> None:
    digest = sha256_file(TOKENIZER_JSON)
    if digest != PIN:
        raise SystemExit("tokenizer.json does not match the pin")
    from tokenizers import Tokenizer

    tokenizer = Tokenizer.from_file(str(TOKENIZER_JSON))
    system = (ROOT / "config" / "prompts" / "system.txt").read_text(encoding="utf-8")
    task = (ROOT / "config" / "prompts" / "task_template.txt").read_text(encoding="utf-8")
    grades = json.loads((ROOT / "outputs" / "stage3" / "who_token_grades.json").read_text(encoding="utf-8"))
    catalogue = {}
    for key, record in grades.items():
        _drug, gene, mutation = key.split("|", 2)
        catalogue[f"{gene}|{mutation}"] = record
    study = study_config()
    report = {
        "stamps": now_stamps(),
        "sealed_files_opened": False,
        "model_called": False,
        "tokenizer_sha256": digest,
        "chat_template": "<|system|>...<|end|><|user|>...<|end|><|assistant|>",
        "chunk_blocks": CHUNK,
        "max_prompt_tokens": CAP,
        "folds": {},
    }
    worst = 0
    for held_out in ("L4", "L2", "L3"):
        report["folds"][held_out] = {}
        for drug in ("RIF", "INH"):
            print("chunk", drug, held_out, flush=True)
            shared = prepare_drug(drug, held_out, study)
            beta, _ = _fit(shared["X"], shared["y"], shared["fit_kwargs"], shared["warnings"], where=f"chunk {drug} {held_out}")
            rows = llm_pack(editor_pack(shared["features"], source_statistics(shared["X"], shared["y"], shared["lineage"], beta, shared["features"])), catalogue=catalogue)
            counts = []
            for index, chunk in enumerate(_chunks(rows)):
                user = render_prompt(task, drug=drug, budget_b=10, kappa=0.25, pack=chunk)
                text = _chat(system, user)
                counts.append(len(tokenizer.encode(text).ids))
            maximum = max(counts) if counts else 0
            worst = max(worst, maximum)
            report["folds"][held_out][drug] = {
                "blocks": len(rows),
                "n_chunks": len(counts),
                "per_chunk_tokens": counts,
                "max_per_chunk_tokens": maximum,
                "within_cap": maximum <= CAP,
                "pack_sha256": sha256_json(rows),
            }
            print(drug, held_out, "max", maximum, flush=True)
    report["maximum_per_chunk_tokens"] = worst
    report["within_cap"] = worst <= CAP
    path = ROOT / "outputs" / "stage4" / "chunk_tokens.json"
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(path)


if __name__ == "__main__":
    main()
