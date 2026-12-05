"""Render the frozen Grok prompts and write hashes. Does not print pack text.

No sealed file is opened. No model is called. Eligible fold_L4 pseudo-targets
are those with at least 100 resistant 12-SNP blocks in the committed counts.
"""

from __future__ import annotations

import hashlib
import json
import os
import re
import sys
from pathlib import Path

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

import numpy as np
import pandas as pd

from core.hashing import sha256_file, sha256_json
from editors.llm_editor import render_prompt
from eval.planted import planted_dataset
from features.llm_pack import LLM_PACK_KEYS, llm_pack
from features.pack import editor_pack, source_statistics
from scripts.stage2_pilot import _fit
from scripts.stage3_pilot import prepare_drug
from scripts.stage3_u3 import _split_layout

BANNED = re.compile(
    r"\b(L[1-7]|lineage|Beijing|Euro-American|East-Asian|Indo-Oceanic|East-African-Indian|Haarlem|LAM|\d+\.\d+\.\d+)\b"
)
BUDGET = 10
KAPPA = 0.25


def _sha(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def _sort_rows(rows: list[dict]) -> list[dict]:
    return sorted(rows, key=lambda row: ((row["members"][0]["gene"] if row["members"] else ""), row["block_id"]))


def _x1(rows: list[dict]) -> list[dict]:
    thinned = []
    for row in rows:
        copy = dict(row)
        copy["beta_sum"] = None
        copy["source_carriers"] = None
        copy["source_resistant_among_carriers"] = None
        copy["source_susceptible_among_carriers"] = None
        copy["stratum_carrier_fraction"] = None
        thinned.append(copy)
    return thinned


def _write(prompt_id: str, system: str, user: str, rows: list[dict], out_dir: Path) -> dict:
    if rows and set(rows[0]) != set(LLM_PACK_KEYS):
        raise RuntimeError(f"{prompt_id} pack schema drifted")
    full = system + "\n" + user
    found = BANNED.search(full)
    if found:
        raise RuntimeError(f"{prompt_id} contains banned marker {found.group(0)}")
    path = out_dir / (prompt_id.replace("/", "__") + ".txt")
    path.write_text(full, encoding="utf-8")
    return {
        "prompt_id": prompt_id,
        "file": str(path.relative_to(ROOT)),
        "blocks": len(rows),
        "characters": len(full),
        "sha256": _sha(full),
        "pack_sha256": sha256_json(rows),
    }


def _catalogue() -> dict:
    grades = json.loads((ROOT / "outputs" / "stage3" / "who_token_grades.json").read_text(encoding="utf-8"))
    catalogue = {}
    for key, record in grades.items():
        _drug, gene, mutation = key.split("|", 2)
        catalogue[f"{gene}|{mutation}"] = record
    return catalogue


def _eligible(drug: str) -> list[str]:
    path = ROOT / "outputs" / "stage3" / f"block_counts_fold_L4_{drug}.json"
    counts = json.loads(path.read_text(encoding="utf-8"))
    return sorted(name for name, row in counts["by_lineage"].items() if int(row["resistant_12snp_blocks"]) >= 100)


def _planted_rows(catalogue: dict) -> list[dict]:
    data = planted_dataset()
    train = data["lineage"] == "L2"
    frame = pd.DataFrame(data["features"])
    frame["gene"] = frame["feature_id"].str.split(":").str[0]
    frame["gene_class"] = "study_gene"
    frame["consequence"] = frame["consequences"].str[0]
    frame["grade_after_rules"] = frame["grade_after_rules"].str[0]
    for column in ("blosum62", "rrdr_codon_distance", "pocket_distance_angstrom"):
        frame[column] = np.nan
    beta, _intercept = _fit(
        data["X"][train],
        data["y"][train],
        {"C": 1.0, "l1_ratio": 0.5, "max_iter": 200, "tol": 0.001, "seed": 20261110},
        [],
        where="planted prompt",
    )
    stats = source_statistics(data["X"][train], data["y"][train], data["lineage"][train], beta, frame)
    return _sort_rows(llm_pack(editor_pack(frame, stats), catalogue=catalogue))


def main() -> None:
    import yaml

    study = yaml.safe_load((ROOT / "config" / "study.yaml").read_text(encoding="utf-8"))
    pair = study["editor"]["common_pair"]
    if int(pair["B"]) != BUDGET or float(pair["kappa"]) != KAPPA:
        raise SystemExit("Refusing: common_pair is not the frozen B=10, kappa=0.25.")
    system = (ROOT / "config" / "prompts" / "system.txt").read_text(encoding="utf-8")
    task = (ROOT / "config" / "prompts" / "task_template.txt").read_text(encoding="utf-8")
    x1 = (ROOT / "config" / "prompts" / "x1_task.txt").read_text(encoding="utf-8")
    catalogue = _catalogue()
    out_dir = ROOT / "outputs" / "stage4" / "prompts"
    out_dir.mkdir(parents=True, exist_ok=True)
    records = []
    for drug in ("RIF", "INH"):
        shared = prepare_drug(drug, "L4", study)
        y = shared["y"]
        lineage = shared["lineage"]
        for name in _eligible(drug):
            train = np.flatnonzero(lineage != name)
            _X, _features, _beta, pack = _split_layout(shared, train, lineage, y, f"prompt {drug} {name}")
            rows = _sort_rows(llm_pack(pack, catalogue=catalogue))
            user = render_prompt(task, drug=drug, budget_b=BUDGET, kappa=KAPPA, pack=rows)
            records.append(_write(f"fold_L4/{drug}/{name}/L", system, user, rows, out_dir))
            x1_rows = _x1(rows)
            x1_user = render_prompt(x1, drug=drug, budget_b=BUDGET, kappa=KAPPA, pack=x1_rows)
            records.append(_write(f"fold_L4/{drug}/{name}/X1", system, x1_user, x1_rows, out_dir))
            print(f"fold_L4/{drug}/{name} blocks {len(rows)}", flush=True)
    planted = _planted_rows(catalogue)
    records.append(_write("synthetic/S5/L", system, render_prompt(task, drug="RIF", budget_b=BUDGET, kappa=KAPPA, pack=planted), planted, out_dir))
    planted_x1 = _x1(planted)
    records.append(
        _write(
            "synthetic/S5/X1",
            system,
            render_prompt(x1, drug="RIF", budget_b=BUDGET, kappa=KAPPA, pack=planted_x1),
            planted_x1,
            out_dir,
        )
    )
    ids = [row["prompt_id"] for row in records]
    if "fold_L4/RIF/L2/L" not in ids:
        raise SystemExit("The pre-declared repeat prompt was not rendered.")
    manifest = {
        "sealed_files_opened": False,
        "model_called": False,
        "editor_output_written": False,
        "system_sha256": sha256_file(ROOT / "config" / "prompts" / "system.txt"),
        "task_sha256": sha256_file(ROOT / "config" / "prompts" / "task_template.txt"),
        "x1_sha256": sha256_file(ROOT / "config" / "prompts" / "x1_task.txt"),
        "budget_b": BUDGET,
        "kappa": KAPPA,
        "repeat_prompt_id": "fold_L4/RIF/L2/L",
        "prompts": records,
    }
    path = ROOT / "outputs" / "stage4" / "prompt_manifest.json"
    path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print("prompts", len(records), "manifest", path.name)


if __name__ == "__main__":
    main()
