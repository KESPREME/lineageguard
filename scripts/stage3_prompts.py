"""Render whitelisted packs and count tokens with the pinned tokenizer.

Does not call a model. Fold_L2 and fold_L3 are rendered only after freeze1-rc1 exists.
"""

from __future__ import annotations

import json
import os
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

os.environ["HF_HUB_OFFLINE"] = "1"
os.environ["TRANSFORMERS_OFFLINE"] = "1"

from core.config import study_config  # noqa: E402
from core.hashing import sha256_json  # noqa: E402
from core.timeutil import now_stamps  # noqa: E402
from editors.llm_editor import render_prompt  # noqa: E402
from features.llm_pack import LLM_PACK_KEYS, llm_pack  # noqa: E402
from features.pack import editor_pack, source_statistics  # noqa: E402
from scripts.stage2_pilot import _fit  # noqa: E402
from scripts.stage3_pilot import prepare_drug  # noqa: E402

TOKENIZER = ROOT / "models" / "phi4-mini"
# Word boundaries, so an amino-acid token such as L203L is not read as lineage L2.
BANNED = re.compile(
    r"\b(L[1-7]|lineage|Beijing|Euro-American|East-Asian|Indo-Oceanic|East-African-Indian|Haarlem|LAM|\d+\.\d+\.\d+)\b"
)


def _tokenizer():
    from tokenizers import Tokenizer

    return Tokenizer.from_file(str(TOKENIZER / "tokenizer.json"))


def _count(tokenizer, text: str) -> int:
    return int(len(tokenizer.encode(text).ids))


def main() -> None:
    tags = subprocess.check_output(["git", "tag", "--list", "freeze1-rc1"], cwd=ROOT, text=True).strip()
    if tags != "freeze1-rc1":
        print("Refusing fold_L2 and fold_L3 packs: freeze1-rc1 is missing.", file=sys.stderr)
        raise SystemExit(2)
    tokenizer_path = TOKENIZER / "tokenizer.json"
    if not tokenizer_path.is_file():
        print("Refusing: the pinned tokenizer.json is not on disk.", file=sys.stderr)
        raise SystemExit(2)
    import hashlib

    digest = hashlib.sha256(tokenizer_path.read_bytes()).hexdigest()
    expected = "382cc235b56c725945e149cc25f191da667c836655efd0857b004320e90e91ea"
    if digest != expected:
        print("Refusing: tokenizer.json hash does not match the pin.", file=sys.stderr)
        raise SystemExit(2)
    catalogue = {}
    grades = json.loads((ROOT / "outputs" / "stage3" / "who_token_grades.json").read_text(encoding="utf-8"))
    for key, record in grades.items():
        _drug, gene, mutation = key.split("|", 2)
        catalogue[f"{gene}|{mutation}"] = record
    tokenizer = _tokenizer()
    system = (ROOT / "config" / "prompts" / "system.txt").read_text(encoding="utf-8")
    task = (ROOT / "config" / "prompts" / "task_template.txt").read_text(encoding="utf-8")
    x1 = (ROOT / "config" / "prompts" / "x1_task.txt").read_text(encoding="utf-8")
    study = study_config()
    report = {
        "stamps": now_stamps(),
        "sealed_files_opened": False,
        "model_called": False,
        "tokenizer_sha256": digest,
        "bootstrap_stability": "null on every row; no per-block stability statistic was computed",
        "who_tier_and_genomic_position": "null when the grade table does not carry them",
        "folds": {},
    }
    for held_out in ("L4", "L2", "L3"):
        report["folds"][held_out] = {}
        for drug in ("RIF", "INH"):
            print("pack", drug, held_out, flush=True)
            shared = prepare_drug(drug, held_out, study)
            beta, _ = _fit(shared["X"], shared["y"], shared["fit_kwargs"], shared["warnings"], where=f"prompt {drug} {held_out}")
            stats = source_statistics(shared["X"], shared["y"], shared["lineage"], beta, shared["features"])
            rows = llm_pack(editor_pack(shared["features"], stats), catalogue=catalogue)
            if rows and set(rows[0]) != set(LLM_PACK_KEYS):
                raise RuntimeError("pack schema drifted")
            prompt = system + "\n" + render_prompt(task, drug=drug, budget_b=10, kappa=0.25, pack=rows)
            # X1 carries no coefficient and no carrier count.
            x1_rows = []
            for row in rows:
                thin = dict(row)
                thin["beta_sum"] = None
                thin["source_carriers"] = None
                thin["source_resistant_among_carriers"] = None
                thin["source_susceptible_among_carriers"] = None
                thin["stratum_carrier_fraction"] = None
                x1_rows.append(thin)
            x1_prompt = system + "\n" + render_prompt(x1, drug=drug, budget_b=10, kappa=0.25, pack=x1_rows)
            for text in (prompt, x1_prompt):
                found = BANNED.search(text)
                if found:
                    raise RuntimeError(f"A rendered prompt contains {found.group(0)}")
            report["folds"][held_out][drug] = {
                "blocks": len(rows),
                "characters": len(prompt),
                "tokens": _count(tokenizer, prompt),
                "chunks_at_20": int(__import__("math").ceil(len(rows) / 20)) if rows else 0,
                "x1_characters": len(x1_prompt),
                "x1_tokens": _count(tokenizer, x1_prompt),
                "pack_sha256": sha256_json(rows),
            }
            print(report["folds"][held_out][drug], flush=True)
    path = ROOT / "outputs" / "stage3" / "prompt_sizes.json"
    path.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(path)


if __name__ == "__main__":
    main()
