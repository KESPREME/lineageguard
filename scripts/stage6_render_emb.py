"""Render the EMB fold_L4 SSX prompts and hash them. Does not score and does not edit.

The tag stage6-screen-plan must already exist. This script writes prompt text.
It does not read a sealed file.
"""

from __future__ import annotations

import hashlib
import json
import os
import re
import sys
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "1")

import numpy as np
import yaml

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from core.hashing import sha256_json  # noqa: E402
from core.paths import RAW  # noqa: E402
from core.timeutil import now_stamps  # noqa: E402
from data_build.dedup import deduplicate  # noqa: E402
from data_build.io_tables import read_table  # noqa: E402
from data_build.labels import build_labels  # noqa: E402
from features.catalogue import load_graded_list_named  # noqa: E402
from features.pack import editor_pack, source_statistics  # noqa: E402
from features.whitelist import assert_names_allowed, pack_key_names  # noqa: E402
from features.who_map import load_genome, map_catalogue, token_grade_lookup  # noqa: E402
from scripts.stage3_u3 import _split_layout  # noqa: E402
from scripts.stage6_screen import _genes_and_loci, _prepare_source, _require_plan  # noqa: E402
from stage5.ssx import eligible_blocks  # noqa: E402

BANNED = re.compile(
    r"\b(L[1-7]|lineage|Beijing|Euro-American|East-Asian|Indo-Oceanic|East-African-Indian|Haarlem|LAM|\d+\.\d+\.\d+)\b"
)
OUT = ROOT / "outputs" / "stage6" / "prompts"


def _sha(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def _ssx_rows(pack: list[dict], features, drug: str, genes: list[str], spec: dict) -> list[dict]:
    eligible = set(
        eligible_blocks(
            features,
            drug,
            {drug: genes},
            set(spec["eligible_consequences"]),
            set(spec["excluded_grades"]),
        )
    )
    rows = []
    for row in pack:
        rows.append(
            {
                "block_id": row["block_id"],
                "protected": bool(row["protected"]),
                "eligible": row["block_id"] in eligible and not row["protected"],
                "grade_after_rules": row["grade_after_rules"],
                "consequence": row["consequences"],
                "gene_class": row["gene_classes"],
                "genes": row["genes"],
                "beta_sum": row["beta_sum"],
                "source_carriers": row["carriers"],
                "source_resistant_among_carriers": row["carrier_resistant"],
                "source_susceptible_among_carriers": row["carrier_susceptible"],
                "stratum_carrier_fraction": row["stratum_carrier_fraction"],
                "evidence_ids": row["evidence_ids"],
            }
        )
    assert_names_allowed(pack_key_names(rows), where="stage 6 SSX pack")
    return rows


def main() -> None:
    plan = _require_plan()
    if "EMB" not in plan["eligible_drugs"]:
        raise SystemExit("EMB is not an eligible drug.")
    inventory = json.loads((ROOT / plan["inventory"]).read_text(encoding="utf-8"))
    study = yaml.safe_load((ROOT / "config" / "study.yaml").read_text(encoding="utf-8"))
    classes = yaml.safe_load((ROOT / "config" / "gene_classes.yaml").read_text(encoding="utf-8"))
    gene_classes = {name: spec["gene_class"] for name, spec in classes["classes"].items()}
    phenotypes = read_table(RAW / "cryptic" / "UKMYC_PHENOTYPES.parquet")
    plates = read_table(RAW / "cryptic" / "UKMYC_PLATES.parquet")
    genomes = read_table(RAW / "cryptic" / "GENOMES.parquet")
    wgs = read_table(RAW / "cryptic" / "WGS_SAMPLES.parquet")
    genome = load_genome(RAW / "cryptic" / "NC_000962.3.fasta")
    entry = inventory["drugs"]["EMB"]
    genes, loci = _genes_and_loci(entry)
    ecoff = float(plan["ecoff_mg_l"]["EMB"])
    labels, _exclusions = build_labels(phenotypes, plates, genomes, "EMB", ecoff)
    cohort, _dedup = deduplicate(labels, wgs)
    catalogue = load_graded_list_named(RAW / "who" / "web_annex_b.bin", {"Ethambutol": "EMB"})
    mutations_ids = set(cohort["UNIQUEID"].astype(str))
    from scripts.stage2_pilot import _mutations

    mapped = map_catalogue(catalogue, _mutations(genes, mutations_ids), loci, genome)
    grades, _conflicts = token_grade_lookup(mapped["rows"], catalogue)
    system = (ROOT / "config" / "prompts" / "stage5_ssx_system.txt").read_text(encoding="utf-8")
    task = (ROOT / "config" / "prompts" / "stage5_ssx_task.txt").read_text(encoding="utf-8")
    shared = _prepare_source(cohort, grades, genes, loci, genome, study, gene_classes, "L4")
    y = shared["y"]
    lineage = shared["lineage"]
    OUT.mkdir(parents=True, exist_ok=True)
    manifest = []
    private = []
    for index, lineage_name in enumerate(plan["pseudo_targets"]["EMB"]["L4"], start=1):
        code = f"P{index}"
        val = np.flatnonzero(lineage == lineage_name)
        train = np.flatnonzero(lineage != lineage_name)
        X, features, beta, _pack = _split_layout(shared, train, lineage, y, f"render EMB {code}")
        stats = source_statistics(X[train], y[train], lineage[train], beta, features)
        editor = editor_pack(features, stats)
        rows = _ssx_rows(editor, features, "EMB", genes, plan["ssx"])
        user = task.format(
            drug="EMB",
            target_code=code,
            budget_b=int(plan["ssx"]["budget_B_max"]),
            kappa=float(plan["ssx"]["kappa_max"]),
            pack_json=json.dumps(rows, sort_keys=True),
        )
        full = system.rstrip() + "\n\n" + user
        found = BANNED.search(json.dumps(rows, sort_keys=True))
        if found:
            raise SystemExit(f"Pack {code} contains banned marker {found.group(0)}")
        path = OUT / f"EMB_{code}.txt"
        path.write_text(full, encoding="utf-8")
        manifest.append(
            {
                "prompt_id": f"EMB/{code}",
                "file": str(path.relative_to(ROOT)),
                "blocks": len(rows),
                "eligible_blocks": sum(1 for row in rows if row["eligible"]),
                "characters": len(full),
                "sha256": _sha(full),
                "pack_sha256": sha256_json(rows),
            }
        )
        private.append({"prompt_id": f"EMB/{code}", "fold": "fold_L4", "lineage": lineage_name})
        print(code, "blocks", len(rows), "sha", manifest[-1]["sha256"], flush=True)
    payload = {
        "stamps": now_stamps(),
        "system_sha256": _sha(system),
        "task_sha256": _sha(task),
        "training_cutoff": "UNVERIFIED",
        "sessions": manifest,
        "responses_written": False,
    }
    (OUT / "manifest.json").write_text(json.dumps(payload, indent=2) + "\n")
    # The lineage key is not in the prompt. Scoring reads it after the responses exist.
    (OUT / "private_map.json").write_text(json.dumps(private, indent=2) + "\n")
    print("WROTE", OUT / "manifest.json")


if __name__ == "__main__":
    main()
