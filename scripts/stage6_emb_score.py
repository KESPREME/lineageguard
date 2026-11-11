"""Score the EMB editor and the E1-E5 comparators. Dev folds only.

Reads the Grok responses only after they exist. Does not read a sealed file.
"""

from __future__ import annotations

import hashlib
import json
import os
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

from core.paths import RAW  # noqa: E402
from core.timeutil import now_stamps  # noqa: E402
from data_build.dedup import deduplicate  # noqa: E402
from data_build.io_tables import read_table  # noqa: E402
from data_build.labels import build_labels  # noqa: E402
from editors.action_space import ActionSpace  # noqa: E402
from editors.deterministic import propose_e1, propose_e2  # noqa: E402
from editors.grid import apply_proposal, attenuation_grid, e3_grid  # noqa: E402
from eval.headroom import h_oracle_max  # noqa: E402
from eval.metrics import brier, sensitivity_specificity  # noqa: E402
from features.catalogue import load_graded_list_named  # noqa: E402
from features.pack import editor_pack, source_statistics  # noqa: E402
from features.who_map import load_genome, map_catalogue, token_grade_lookup  # noqa: E402
from models.logistic import fit_logistic  # noqa: E402
from postprocess.intercept import sigmoid  # noqa: E402
from postprocess.threshold import operating_threshold  # noqa: E402
from scripts.stage2_pilot import _mutations, _predict_mode  # noqa: E402
from scripts.stage3_pilot import _propose  # noqa: E402
from scripts.stage3_u3 import _split_layout  # noqa: E402
from scripts.stage6_screen import _attenuation, _genes_and_loci, _prepare_source, _require_plan, _ssx  # noqa: E402
from stage5.ssx import apply_action, block_index, kappa_of, predict, sign_safe  # noqa: E402

COMMON = ActionSpace()
OUT = ROOT / "outputs" / "stage6"


def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _items(shared, names, drug_where):
    y = shared["y"]
    lineage = shared["lineage"]
    items = []
    for name in names:
        val = np.flatnonzero(lineage == name)
        train = np.flatnonzero(lineage != name)
        X, features, beta, _pack = _split_layout(shared, train, lineage, y, f"{drug_where} {name}")
        stats = source_statistics(X[train], y[train], lineage[train], beta, features)
        pack = editor_pack(features, stats)
        items.append(
            {
                "lineage": name,
                "train": train,
                "val": val,
                "X": X,
                "y": y,
                "features": features,
                "beta": beta,
                "pack": pack,
                "block_ids": features["block_id"].astype(str).tolist(),
                "protected": set(features.loc[features["protected"].astype(bool), "block_id"].astype(str)),
            }
        )
    return items


def _family(items, points, propose):
    scored = []
    for point in points:
        folds = []
        for item in items:
            proposal = propose(item["pack"], point)
            allowed = COMMON.by_block(item["pack"])
            result = apply_proposal(
                item["beta"], item["block_ids"], item["protected"], proposal, item["X"][item["train"]], point, allowed
            )
            probability = _predict_mode(
                "source_intercept_mle",
                item["X"][item["train"]],
                item["y"][item["train"]],
                item["X"][item["val"]],
                result["beta"],
                item["beta"],
                0.0,
            )
            folds.append(float(brier(item["y"][item["val"]], probability)))
        scored.append((float(np.mean(folds)), point))
    scored.sort(key=lambda pair: (pair[0], str(pair[1].get("name"))))
    return scored[0][1], scored[0][0]


def _apply_named(item, point, proposal):
    allowed = COMMON.by_block(item["pack"])
    result = apply_proposal(
        item["beta"], item["block_ids"], item["protected"], proposal, item["X"][item["train"]], point, allowed
    )
    probability = _predict_mode(
        "source_intercept_mle",
        item["X"][item["train"]],
        item["y"][item["train"]],
        item["X"][item["val"]],
        result["beta"],
        item["beta"],
        0.0,
    )
    return result, probability


def _e4_e5(item, blocks, fit_kwargs):
    base = _predict_mode(
        "source_intercept_mle",
        item["X"][item["train"]],
        item["y"][item["train"]],
        item["X"][item["val"]],
        item["beta"],
        item["beta"],
        0.0,
    )
    if not blocks:
        return base, base, []
    allowed = COMMON.by_block(item["pack"])
    masked = apply_proposal(
        item["beta"],
        item["block_ids"],
        item["protected"],
        [{"block_id": block, "scale": min(allowed.get(block, (1.0,))), "points": 1.0} for block in blocks],
        item["X"][item["train"]],
        {"identity": False, "B": max(len(blocks), 1), "kappa": 1.0},
        allowed,
    )
    e4 = _predict_mode(
        "source_intercept_mle",
        item["X"][item["train"]],
        item["y"][item["train"]],
        item["X"][item["val"]],
        masked["beta"],
        item["beta"],
        0.0,
    )
    keep = np.array([block not in set(blocks) for block in item["block_ids"]])
    if keep.any() and len(np.unique(item["y"][item["train"]])) > 1:
        beta_refit, intercept = fit_logistic(item["X"][item["train"]][:, keep], item["y"][item["train"]], **fit_kwargs)
        full = np.zeros_like(item["beta"])
        full[np.flatnonzero(keep)] = beta_refit
        e5 = sigmoid(intercept + item["X"][item["val"]] @ full)
    else:
        e5 = base
    accepted = [str(edit["block_id"]) for edit in masked.get("accepted", []) if edit.get("scale", 1.0) != 1.0]
    return e4, e5, accepted


def _grok(item, edits, eligible, kappa_max):
    groups = block_index(item["block_ids"])
    current = np.asarray(item["beta"], dtype=float).copy()
    accepted = []
    rejected = []
    for edit in edits:
        block = str(edit["block_id"])
        reason = None
        if block not in groups:
            reason = "unknown_block"
        elif block in item["protected"]:
            reason = "protected"
        elif block not in eligible:
            reason = "not_eligible"
        else:
            trial = apply_action(current, groups[block], edit["action"], float(edit["value"]))
            if not sign_safe(current, trial, groups[block], edit["action"], float(edit["value"])):
                reason = "sign"
            elif kappa_of(item["X"][item["train"]], item["beta"], trial) > kappa_max + 1e-12:
                reason = "kappa"
            else:
                current = trial
                accepted.append(edit)
        if reason:
            rejected.append({"block_id": block, "reason": reason})
    probability, _intercept = predict(item["X"][item["train"]], item["y"][item["train"]], item["X"][item["val"]], current)
    protected_index = [int(index) for block in item["protected"] if block in groups for index in groups[block]]
    if protected_index:
        protected_changed = bool(np.any(np.abs(current[protected_index] - item["beta"][protected_index]) > 1e-12))
    else:
        protected_changed = False
    sign_ok = True
    for edit in accepted:
        columns = groups[str(edit["block_id"])]
        if not sign_safe(item["beta"], current, columns, edit["action"], float(edit["value"])):
            sign_ok = False
    return {
        "probability": probability,
        "accepted": accepted,
        "rejected": rejected,
        "n_accepted": len(accepted),
        "protected_coefficient_changed": protected_changed,
        "sign_safe": sign_ok,
        "kappa": float(kappa_of(item["X"][item["train"]], item["beta"], current)),
    }


def _locked(item, edited):
    base = _predict_mode(
        "source_intercept_mle",
        item["X"][item["train"]],
        item["y"][item["train"]],
        item["X"][item["train"]],
        item["beta"],
        item["beta"],
        0.0,
    )
    locked = operating_threshold(item["y"][item["train"]], base, target_specificity=0.98)
    target_base = _predict_mode(
        "source_intercept_mle",
        item["X"][item["train"]],
        item["y"][item["train"]],
        item["X"][item["val"]],
        item["beta"],
        item["beta"],
        0.0,
    )
    b0 = sensitivity_specificity(item["y"][item["val"]], target_base, locked["threshold"])
    new = sensitivity_specificity(item["y"][item["val"]], edited, locked["threshold"])
    return {
        "threshold": locked["threshold"],
        "b0": b0,
        "edited": new,
        "se_margin_ok": bool(new["sensitivity"] >= b0["sensitivity"] - 0.02),
        "sp_margin_ok": bool(new["specificity"] >= b0["specificity"] - 0.01),
    }


def main() -> None:
    plan = _require_plan()
    study = yaml.safe_load((ROOT / "config" / "study.yaml").read_text(encoding="utf-8"))
    classes = yaml.safe_load((ROOT / "config" / "gene_classes.yaml").read_text(encoding="utf-8"))
    gene_classes = {name: spec["gene_class"] for name, spec in classes["classes"].items()}
    inventory = json.loads((ROOT / plan["inventory"]).read_text(encoding="utf-8"))
    private = {row["prompt_id"]: row["lineage"] for row in json.loads((OUT / "prompts" / "private_map.json").read_text())}
    responses = {}
    for path in sorted((OUT / "grok_responses").glob("EMB_P*.json")):
        responses[path.stem] = json.loads(path.read_text())
    phenotypes = read_table(RAW / "cryptic" / "UKMYC_PHENOTYPES.parquet")
    plates = read_table(RAW / "cryptic" / "UKMYC_PLATES.parquet")
    genomes = read_table(RAW / "cryptic" / "GENOMES.parquet")
    wgs = read_table(RAW / "cryptic" / "WGS_SAMPLES.parquet")
    genome = load_genome(RAW / "cryptic" / "NC_000962.3.fasta")
    entry = inventory["drugs"]["EMB"]
    genes, loci = _genes_and_loci(entry)
    labels, _ = build_labels(phenotypes, plates, genomes, "EMB", float(plan["ecoff_mg_l"]["EMB"]))
    cohort, _ = deduplicate(labels, wgs)
    catalogue = load_graded_list_named(RAW / "who" / "web_annex_b.bin", {"Ethambutol": "EMB"})
    mapped = map_catalogue(catalogue, _mutations(genes, set(cohort["UNIQUEID"].astype(str))), loci, genome)
    grades, _conflicts = token_grade_lookup(mapped["rows"], catalogue)
    e3_config = study["editor"]["e3"]
    e1_difference = float(study["editor"]["e1_lineage_difference_min"])
    fit_kwargs = {
        "C": 1.0,
        "l1_ratio": 0.5,
        "max_iter": int(study["model"]["max_iter"]),
        "tol": float(study["model"]["tol"]),
        "seed": int(study["model"]["seed"]),
    }
    rows = []
    for held_out, names in plan["pseudo_targets"]["EMB"].items():
        print("fold", held_out, flush=True)
        shared = _prepare_source(cohort, grades, genes, loci, genome, study, gene_classes, held_out)
        items = _items(shared, names, f"EMB {held_out}")
        e3_point, e3_inner = _family(items, e3_grid(), lambda pack, point: _propose(pack, e3_config, point))
        e1_point, e1_inner = _family(
            items,
            attenuation_grid(),
            lambda pack, point: [] if point.get("identity") else propose_e1(pack, difference_min=e1_difference, multiplier=point["multiplier"]),
        )
        e2_point, e2_inner = _family(
            items,
            attenuation_grid(),
            lambda pack, point: [] if point.get("identity") else propose_e2(pack, multiplier=point["multiplier"]),
        )
        from stage5.ssx import eligible_blocks

        for item in items:
            identity = _predict_mode(
                "source_intercept_mle", item["X"][item["train"]], item["y"][item["train"]], item["X"][item["val"]], item["beta"], item["beta"], 0.0
            )
            identity_brier = float(brier(item["y"][item["val"]], identity))
            e1_result, e1_p = _apply_named(
                item,
                e1_point,
                [] if e1_point.get("identity") else propose_e1(item["pack"], difference_min=e1_difference, multiplier=e1_point["multiplier"]),
            )
            e2_result, e2_p = _apply_named(
                item,
                e2_point,
                [] if e2_point.get("identity") else propose_e2(item["pack"], multiplier=e2_point["multiplier"]),
            )
            e3_result, e3_p = _apply_named(item, e3_point, _propose(item["pack"], e3_config, e3_point))
            e3_blocks = sorted({str(edit["block_id"]) for edit in e3_result.get("accepted", []) if edit.get("scale", 1.0) != 1.0})
            e4_p, e5_p, _e4_blocks = _e4_e5(item, e3_blocks, fit_kwargs)
            attenuation = _attenuation(item["X"], item["features"], item["beta"], item["y"], item["train"], item["val"])
            ssx = _ssx(item["X"], item["features"], item["beta"], item["y"], item["train"], item["val"], "EMB", genes, plan["ssx"])
            row = {
                "fold": f"fold_{held_out}",
                "lineage": item["lineage"],
                "l1_non_confirmatory": item["lineage"] == "L1",
                "n": int(len(item["val"])),
                "identity_brier": identity_brier,
                "E1_brier": float(brier(item["y"][item["val"]], e1_p)),
                "E2_brier": float(brier(item["y"][item["val"]], e2_p)),
                "E3_brier": float(brier(item["y"][item["val"]], e3_p)),
                "E4_brier": float(brier(item["y"][item["val"]], e4_p)),
                "E5_brier": float(brier(item["y"][item["val"]], e5_p)),
                "attenuation_h_oracle": attenuation["h_oracle"],
                "ssx_oracle_gain": ssx["gain"],
                "e1_point": e1_point.get("name"),
                "e2_point": e2_point.get("name"),
                "e3_point": e3_point.get("name"),
                "e1_inner_mean_brier": e1_inner,
                "e2_inner_mean_brier": e2_inner,
                "e3_inner_mean_brier": e3_inner,
                "e3_protected_accepted": sorted(
                    block for block in e3_blocks if block in item["protected"]
                ),
            }
            for key, probability in (("E1", e1_p), ("E2", e2_p), ("E3", e3_p), ("E4", e4_p), ("E5", e5_p)):
                row[f"gain_{key}_vs_identity"] = identity_brier - float(brier(item["y"][item["val"]], probability))
            if held_out == "L4":
                prompt_id = next(key for key, lineage_name in private.items() if lineage_name == item["lineage"])
                payload = responses[prompt_id.replace("EMB/", "EMB_")]
                eligible = set(
                    eligible_blocks(
                        item["features"],
                        "EMB",
                        {"EMB": genes},
                        set(plan["ssx"]["eligible_consequences"]),
                        set(plan["ssx"]["excluded_grades"]),
                    )
                )
                grok = _grok(item, payload["edits"], eligible, float(plan["ssx"]["kappa_max"]))
                grok_brier = float(brier(item["y"][item["val"]], grok["probability"]))
                row["grok"] = {
                    "prompt_id": prompt_id,
                    "response_sha256": _sha(OUT / "grok_responses" / f"{prompt_id.replace('EMB/', 'EMB_')}.json"),
                    "n_proposed": len(payload["edits"]),
                    "n_accepted": grok["n_accepted"],
                    "rejected": grok["rejected"],
                    "brier": grok_brier,
                    "gain_vs_identity": identity_brier - grok_brier,
                    "gain_vs_E3": float(brier(item["y"][item["val"]], e3_p)) - grok_brier,
                    "gain_vs_attenuation_oracle": (identity_brier - attenuation["h_oracle"]) - grok_brier,
                    "gain_vs_ssx_oracle": (identity_brier - ssx["gain"]) - grok_brier,
                    "protected_coefficient_changed": grok["protected_coefficient_changed"],
                    "sign_safe": grok["sign_safe"],
                    "kappa": grok["kappa"],
                    "operating": _locked(item, grok["probability"]),
                }
            rows.append(row)
            print(" scored", held_out, item["lineage"], "identity", round(identity_brier, 5), flush=True)
    grok_rows = [row["grok"] for row in rows if "grok" in row]
    payload = {
        "stamps": now_stamps(),
        "drug": "EMB",
        "label": "DEV-ONLY",
        "editor": "Grok 4.7",
        "training_cutoff": "UNVERIFIED",
        "prompt_commit": "a955fb5b6259fbd663dd5c8225727fa498a4733a",
        "sealed_files_opened": False,
        "holm": "not_applied_one_drug",
        "targets": rows,
        "grok_median_gain_vs_identity": float(np.median([row["gain_vs_identity"] for row in grok_rows])) if grok_rows else None,
        "grok_median_gain_vs_E3": float(np.median([row["gain_vs_E3"] for row in grok_rows])) if grok_rows else None,
        "grok_calls": len(grok_rows),
    }
    (OUT / "emb_editor.json").write_text(json.dumps(payload, indent=2) + "\n")
    print("WROTE", OUT / "emb_editor.json")


if __name__ == "__main__":
    main()
