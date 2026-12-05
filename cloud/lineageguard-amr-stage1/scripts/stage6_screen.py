"""Stage 6 G0 and headroom gates. Dev pseudo-targets only.

Refuses to start unless the tag stage6-screen-plan exists.
Does not read a sealed file, does not write raw or derived data, and does not
call an editor. RIF and INH are not fit.
"""

from __future__ import annotations

import hashlib
import json
import os
import subprocess
import sys
import time
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "1")

import numpy as np
import yaml

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from core.paths import RAW  # noqa: E402
from core.timeutil import now_stamps  # noqa: E402
from data_build.dedup import deduplicate  # noqa: E402
from data_build.io_tables import read_table  # noqa: E402
from data_build.labels import build_labels  # noqa: E402
from editors.action_space import ActionSpace  # noqa: E402
from eval.headroom import delta_from_briers, h_oracle_max  # noqa: E402
from eval.metrics import brier  # noqa: E402
from features.alleles import Locus  # noqa: E402
from features.catalogue import load_graded_list_named  # noqa: E402
from features.matrix import build_matrix  # noqa: E402
from features.who_map import load_genome, map_catalogue, token_grade_lookup  # noqa: E402
from pilot.diagnostics import oracle_path  # noqa: E402
from scripts.stage2_pilot import _mutations, _predict_mode  # noqa: E402
from scripts.stage3_u3 import _split_layout  # noqa: E402
from scripts.stage5_ceiling import _blocks_for  # noqa: E402
from stage5.ceiling import cross_fit_ceiling  # noqa: E402
from stage5.ssx import block_index, eligible_blocks, greedy_oracle  # noqa: E402

OUT = ROOT / "outputs" / "stage6"
COMMON = ActionSpace()


def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _require_plan() -> dict:
    tags = subprocess.check_output(["git", "tag", "--list", "stage6-screen-plan"], cwd=ROOT, text=True).strip()
    if tags != "stage6-screen-plan":
        raise SystemExit("Refusing: tag stage6-screen-plan is missing. No fit is started.")
    plan = yaml.safe_load((ROOT / "config" / "stage6_screen.yaml").read_text(encoding="utf-8"))
    inventory_sha = _sha(ROOT / plan["inventory"])
    if inventory_sha != plan["inventory_file_sha256"]:
        raise SystemExit("Refusing: the inventory file hash does not match the screen plan.")
    return plan


def _median(values: list[float]) -> float | None:
    if not values:
        return None
    return float(np.median(np.asarray(values, dtype=float)))


def _genes_and_loci(entry: dict) -> tuple[list[str], dict[str, Locus]]:
    genes = []
    loci = {}
    for gene, spec in entry["gene_coordinates"].items():
        coord = spec["coordinates"]
        if coord == "UNVERIFIED" or not isinstance(coord, dict):
            continue
        genes.append(gene)
        loci[gene] = Locus(gene=gene, start=int(coord["start"]), end=int(coord["end"]), strand=str(coord["strand"]))
    return sorted(genes), loci


def _prepare_source(cohort: pd.DataFrame, grades: dict, genes: list[str], loci: dict, genome: str, study: dict, gene_classes: dict, held_out: str) -> dict:
    source = cohort[cohort["LINEAGE_CODE"].astype(str) != held_out].reset_index(drop=True)
    if (source["LINEAGE_CODE"].astype(str) == held_out).any():
        raise RuntimeError(f"fold_{held_out} source contains its held-out lineage.")
    mutations = _mutations(genes, set(source["UNIQUEID"].astype(str)))
    built = build_matrix(
        mutations,
        source,
        drug=str(source["DRUG"].iloc[0]),
        grades=grades,
        gene_classes=gene_classes,
        pocket_distance=None,
        af_threshold=0.75,
        min_carriers=int(study["features"]["min_carriers"]),
        linkage_r=float(study["features"]["linkage_abs_r"]),
        genes=genes,
        loci=loci,
        genome=genome,
        collision_index={},
    )
    features = built["features"].reset_index(drop=True)
    return {
        "source_rows": int(len(source)),
        "source": source,
        "lineage": built["lineage"],
        "y": built["y"],
        "built": built,
        "features": features,
        "X": built["X"],
        "fit_kwargs": {
            "C": 1.0,
            "l1_ratio": 0.5,
            "max_iter": int(study["model"]["max_iter"]),
            "tol": float(study["model"]["tol"]),
            "seed": int(study["model"]["seed"]),
        },
        "warnings": [],
        "min_carriers": int(study["features"]["min_carriers"]),
    }


def _attenuation(X, features, beta, y, train, val) -> dict:
    block_ids = features["block_id"].astype(str).tolist()
    protected = set(features.loc[features["protected"].astype(bool), "block_id"].astype(str))
    pack = [
        {
            "block_id": str(row.block_id),
            "protected": bool(row.protected),
            "grade_after_rules": [str(row.grade_after_rules)],
            "consequences": [str(row.consequence)],
        }
        for row in features.itertuples(index=False)
    ]
    # One row per block. A block is protected if any member is.
    by_block: dict[str, dict] = {}
    for row in pack:
        current = by_block.get(row["block_id"])
        if current is None:
            by_block[row["block_id"]] = row
            continue
        current["protected"] = current["protected"] or row["protected"]
        current["grade_after_rules"].extend(row["grade_after_rules"])
        current["consequences"].extend(row["consequences"])
    scales = COMMON.by_block(list(by_block.values()))
    paths = []
    for kappa in (0.1, 0.25, 0.5):
        path = oracle_path(
            X[train],
            y[train],
            X[val],
            y[val],
            beta,
            block_ids,
            protected,
            kappa=kappa,
            max_edits=20,
            block_scales=scales,
        )
        paths.append({"kappa": path["kappa"], "at_budget": path["at_budget"], "n_steps": len(path["steps"]) - 1})
    return {"h_oracle": h_oracle_max(paths), "paths": paths}


def _ssx(X, features, beta, y, train, val, drug: str, genes: list[str], spec: dict) -> dict:
    groups = block_index(features["block_id"].astype(str).tolist())
    eligible = set(
        eligible_blocks(
            features,
            drug,
            {drug: genes},
            set(spec["eligible_consequences"]),
            set(spec["excluded_grades"]),
        )
    )
    protected = set(features.loc[features["protected"].astype(bool), "block_id"].astype(str))
    result = greedy_oracle(
        X[train],
        y[train],
        X[val],
        y[val],
        beta,
        groups,
        eligible,
        protected,
        budget=int(spec["budget_B_max"]),
        kappa_max=float(spec["kappa_max"]),
    )
    return {
        "gain": float(result["gain"]),
        "b0_brier": float(result["b0_brier"]),
        "brier": float(result["brier"]),
        "n_edits": int(result["n_edits"]),
        "kappa": float(result["kappa"]),
        "n_eligible_blocks": len(eligible),
    }


def _ceiling(shared, study_spec, held_out, lineage_name, blocks) -> dict:
    """Stage 5 ceiling. The addressable-share helper is RIF/INH-only, so it is not called."""
    y = shared["y"]
    lineage = shared["lineage"]
    val = np.flatnonzero(lineage == lineage_name)
    train = np.flatnonzero(lineage != lineage_name)
    X, features, beta, _pack = _split_layout(shared, train, lineage, y, f"stage6 ceiling {held_out} {lineage_name}")
    fit_kwargs = {
        "l1_ratio": float(study_spec["l1_ratio"]),
        "max_iter": int(study_spec["max_iter"]),
        "tol": float(study_spec["tol"]),
        "seed": int(study_spec["seed"]),
    }
    ceiling = cross_fit_ceiling(X[val], y[val], blocks[val], study_spec, fit_kwargs)
    base = _predict_mode("source_intercept_mle", X[train], y[train], X[val], beta, beta, 0.0)
    scored = np.isfinite(ceiling["probability"])
    if scored.any():
        gain = float(brier(y[val][scored], base[scored]) - brier(y[val][scored], ceiling["probability"][scored]))
        ceiling_brier = float(brier(y[val][scored], ceiling["probability"][scored]))
    else:
        gain = None
        ceiling_brier = None
    return {
        "b0_brier": float(brier(y[val], base)),
        "gain": gain,
        "ceiling_brier": ceiling_brier,
        "unscored_rows": ceiling["unscored_rows"],
        "X": X,
        "features": features,
        "beta": beta,
        "train": train,
        "val": val,
        "y": y,
    }


def _pass(median: float | None, delta: float) -> bool:
    return median is not None and median >= delta


def _one_drug(code, plan, inventory, study, ceiling_spec, gene_classes, phenotypes, plates, genomes, wgs, genome, catalogue) -> dict:
    entry = inventory["drugs"][code]
    if not entry["eligible_for_fit"]:
        raise RuntimeError(f"{code} is not eligible in the inventory. The plan and the inventory disagree.")
    ecoff = float(plan["ecoff_mg_l"][code])
    if float(entry["ecoff_mg_l"]) != ecoff:
        raise RuntimeError(f"{code} ECOFF in the plan does not match the inventory.")
    genes, loci = _genes_and_loci(entry)
    labels, exclusions = build_labels(phenotypes, plates, genomes, code, ecoff)
    cohort, dedup_counts = deduplicate(labels, wgs)
    drug_catalogue = catalogue[catalogue["drug"] == code]
    mutations = _mutations(genes, set(cohort["UNIQUEID"].astype(str)))
    mapped = map_catalogue(drug_catalogue, mutations, loci, genome)
    grades, conflicts = token_grade_lookup(mapped["rows"], drug_catalogue)
    targets = []
    for held_out, lineages in plan["pseudo_targets"][code].items():
        print(" prepare", code, held_out, flush=True)
        shared = _prepare_source(cohort, grades, genes, loci, genome, study, gene_classes, held_out)
        blocks = _blocks_for(shared)
        for lineage_name in lineages:
            print(" target", code, held_out, lineage_name, flush=True)
            t0 = time.process_time()
            ceiling = _ceiling(shared, ceiling_spec, held_out, lineage_name, blocks)
            attenuation = _attenuation(ceiling["X"], ceiling["features"], ceiling["beta"], ceiling["y"], ceiling["train"], ceiling["val"])
            ssx = _ssx(ceiling["X"], ceiling["features"], ceiling["beta"], ceiling["y"], ceiling["train"], ceiling["val"], code, genes, plan["ssx"])
            elapsed = time.process_time() - t0
            row = {
                "drug": code,
                "fold": f"fold_{held_out}",
                "lineage": lineage_name,
                "l1_non_confirmatory": lineage_name == "L1",
                "n": int(len(ceiling["val"])),
                "n_resistant": int((ceiling["y"][ceiling["val"]] == 1).sum()),
                "n_features": int(ceiling["X"].shape[1]),
                "b0_brier": ceiling["b0_brier"],
                "ceiling_gain": ceiling["gain"],
                "ceiling_brier": ceiling["ceiling_brier"],
                "unscored_rows": ceiling["unscored_rows"],
                "attenuation_h_oracle": attenuation["h_oracle"],
                "attenuation_paths": attenuation["paths"],
                "ssx_gain": ssx["gain"],
                "ssx_n_edits": ssx["n_edits"],
                "ssx_kappa": ssx["kappa"],
                "ssx_eligible_blocks": ssx["n_eligible_blocks"],
                "process_seconds": elapsed,
            }
            targets.append(row)
            print(
                " done",
                code,
                held_out,
                lineage_name,
                "G0",
                row["ceiling_gain"],
                "att",
                row["attenuation_h_oracle"],
                "ssx",
                row["ssx_gain"],
                "s",
                round(elapsed, 1),
                flush=True,
            )
    briers = [row["b0_brier"] for row in targets]
    delta = delta_from_briers(briers)
    ceiling_gains = [row["ceiling_gain"] for row in targets if row["ceiling_gain"] is not None]
    att = [row["attenuation_h_oracle"] for row in targets]
    ssx_gains = [row["ssx_gain"] for row in targets]
    summary = {
        "drug": code,
        "status": "scored",
        "who_name": entry["who_name"],
        "ecoff_mg_l": ecoff,
        "genes": genes,
        "labelled_rows": exclusions.get("labelled_rows"),
        "rows_after_dedup": dedup_counts.get("rows_after_subject_dedup"),
        "grade_conflicts": len(conflicts),
        "catalogue_rows": int(len(drug_catalogue)),
        "mapped_tokens": len(grades),
        "delta": delta,
        "n_targets": len(targets),
        "median_ceiling_gain": _median(ceiling_gains),
        "median_attenuation_h": _median(att),
        "median_ssx_gain": _median(ssx_gains),
        "G0_pass": _pass(_median(ceiling_gains), delta["delta"]) and len(ceiling_gains) == len(targets),
        "attenuation_pass": _pass(_median(att), delta["delta"]),
        "ssx_pass": _pass(_median(ssx_gains), delta["delta"]),
        "targets": targets,
    }
    summary["carried_forward"] = bool(summary["G0_pass"] and (summary["attenuation_pass"] or summary["ssx_pass"]))
    return summary


def main() -> None:
    plan = _require_plan()
    inventory = json.loads((ROOT / plan["inventory"]).read_text(encoding="utf-8"))
    study = yaml.safe_load((ROOT / "config" / "study.yaml").read_text(encoding="utf-8"))
    ceiling_spec = yaml.safe_load((ROOT / "config" / "studyC_exploration.yaml").read_text(encoding="utf-8"))["ceiling"]
    classes = yaml.safe_load((ROOT / "config" / "gene_classes.yaml").read_text(encoding="utf-8"))
    gene_classes = {name: spec["gene_class"] for name, spec in classes["classes"].items()}
    phenotypes = read_table(RAW / "cryptic" / "UKMYC_PHENOTYPES.parquet")
    plates = read_table(RAW / "cryptic" / "UKMYC_PLATES.parquet")
    genomes = read_table(RAW / "cryptic" / "GENOMES.parquet")
    wgs = read_table(RAW / "cryptic" / "WGS_SAMPLES.parquet")
    genome = load_genome(RAW / "cryptic" / "NC_000962.3.fasta")
    name_to_code = {
        inventory["drugs"][code]["who_name"]: code
        for code in plan["eligible_drugs"]
    }
    catalogue = load_graded_list_named(RAW / "who" / "web_annex_b.bin", name_to_code)
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "by_drug").mkdir(exist_ok=True)
    started = time.process_time()
    summaries = []
    for code in plan["eligible_drugs"]:
        print("DRUG", code, flush=True)
        try:
            summary = _one_drug(
                code,
                plan,
                inventory,
                study,
                ceiling_spec,
                gene_classes,
                phenotypes,
                plates,
                genomes,
                wgs,
                genome,
                catalogue,
            )
        except Exception as exc:  # noqa: BLE001 — a failed drug is recorded, not given a score.
            import traceback

            traceback.print_exc()
            summary = {
                "drug": code,
                "status": "FAILED",
                "error": f"{type(exc).__name__}: {exc}",
                "carried_forward": False,
                "G0_pass": False,
                "attenuation_pass": False,
                "ssx_pass": False,
            }
        (OUT / "by_drug" / f"{code}.json").write_text(json.dumps(summary, indent=2, default=str) + "\n")
        summaries.append({key: value for key, value in summary.items() if key != "targets"})
        print("SUMMARY", code, "carry", summary.get("carried_forward"), flush=True)
    carried = [row["drug"] for row in summaries if row["carried_forward"]]
    payload = {
        "stamps": now_stamps(),
        "plan_tag": "stage6-screen-plan",
        "plan_commit": subprocess.check_output(["git", "rev-parse", "stage6-screen-plan^{}"], cwd=ROOT, text=True).strip(),
        "label": "DEV-ONLY",
        "sealed_files_opened": False,
        "raw_files_modified": False,
        "grok_calls": 0,
        "process_seconds": time.process_time() - started,
        "drugs": summaries,
        "per_target_files": [f"outputs/stage6/by_drug/{code}.json" for code in plan["eligible_drugs"]],
        "carried_forward": carried,
        "holm": "not_applied" if len(carried) < 2 else "pending_realised_comparison",
        "editor": "not_run" if not carried else "pending",
    }
    (OUT / "gates.json").write_text(json.dumps(payload, indent=2) + "\n")
    print("WROTE", OUT / "gates.json", "carried", carried)


if __name__ == "__main__":
    main()
