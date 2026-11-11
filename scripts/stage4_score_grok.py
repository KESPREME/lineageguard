"""Score the logged Grok responses. Descriptive only. Run 0 is the primary.

Does not open a sealed file. Does not rewrite a prompt.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import yaml

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from editors.action_space import ActionSpace  # noqa: E402
from editors.grid import apply_proposal  # noqa: E402
from editors.llm_editor import parse_edit_json  # noqa: E402
from editors.random_edit import random_edits  # noqa: E402
from eval.metrics import brier  # noqa: E402
from eval.planted import planted_dataset, selectivity  # noqa: E402
from features.pack import editor_pack, source_statistics  # noqa: E402
from pilot.diagnostics import oracle_path  # noqa: E402
from postprocess.intercept import refit_intercept, sigmoid  # noqa: E402
from scripts.stage2_bootstrap import _groups, _replay  # noqa: E402
from scripts.stage2_pilot import _fit  # noqa: E402
from scripts.stage3_pilot import _propose, prepare_drug  # noqa: E402
from scripts.stage3_u3 import _split_layout  # noqa: E402
COMMON = ActionSpace()
RESPONSES = ROOT / "outputs" / "stage4" / "grok_responses"


def _probs(X_train, y_train, X_val, beta) -> np.ndarray:
    intercept = refit_intercept(X_train @ beta, y_train)
    return sigmoid(intercept + X_val @ beta)


def _load(prompt_id: str, run_index: int) -> dict:
    name = prompt_id.replace("/", "__") + f"__run{run_index}.json"
    return json.loads((RESPONSES / name).read_text(encoding="utf-8"))


def _audit(edits, pack, applied) -> dict:
    by_id = {str(row["block_id"]): row for row in pack}
    classes = []
    for edit in applied["accepted"]:
        if edit.get("scale", 1.0) == 1.0 or edit.get("abstain"):
            continue
        row = by_id[edit["block_id"]]
        classes.append(COMMON.block_class(row))
    return {
        "accepted_block_classes": classes,
        "n_group45_or_silent": sum(item == "group45_or_silent" for item in classes),
        "n_group3_unlisted_or_pooled": sum(item == "group3_unlisted_or_pooled" for item in classes),
        "n_protected_accepted_changed": sum(item == "protected" for item in classes),
        "rejected": applied["rejected"],
        "kappa_used": applied["kappa_used"],
        "n_proposed": len(edits),
        "n_accepted_changes": applied["n_edited_blocks"],
    }


def _score_target(shared, study, drug, lineage_name, e3_point) -> dict:
    y = shared["y"]
    lineage = shared["lineage"]
    val = np.flatnonzero(lineage == lineage_name)
    train = np.flatnonzero(lineage != lineage_name)
    X, features, beta, pack = _split_layout(shared, train, lineage, y, f"score {drug} {lineage_name}")
    block_ids = features["block_id"].astype(str).tolist()
    protected = set(features.loc[features["protected"], "block_id"].astype(str))
    allowed = COMMON.by_block(pack)
    base = _probs(X[train], y[train], X[val], beta)
    b0 = float(brier(y[val], base))
    proposal = _propose(pack, study["editor"]["e3"], e3_point)
    e3_beta = apply_proposal(beta, block_ids, protected, proposal, X[train], e3_point, allowed)["beta"]
    e3 = float(brier(y[val], _probs(X[train], y[train], X[val], e3_beta)))
    r1_edits = random_edits(pack, n_edits=10, scales=[0.75, 0.5, 0.0], seed=20261111, allowed_scales=allowed)
    r1_applied = apply_proposal(beta, block_ids, protected, r1_edits, X[train], {"B": 10, "kappa": 0.25}, allowed)
    r1 = float(brier(y[val], _probs(X[train], y[train], X[val], r1_applied["beta"])))
    return {
        "X": X,
        "y": y,
        "train": train,
        "val": val,
        "beta": beta,
        "pack": pack,
        "block_ids": block_ids,
        "protected": protected,
        "allowed": allowed,
        "b0": b0,
        "e3": e3,
        "r1": r1,
        "oracle": None,
        "oracle_meta": None,
        "r1_rejected": r1_applied["rejected"],
    }


def _apply_arm(state, edits) -> dict:
    applied = apply_proposal(
        state["beta"], state["block_ids"], state["protected"], edits,
        state["X"][state["train"]], {"B": 10, "kappa": 0.25}, state["allowed"],
    )
    score = float(brier(state["y"][state["val"]], _probs(state["X"][state["train"]], state["y"][state["train"]], state["X"][state["val"]], applied["beta"])))
    return {
        "brier": score,
        "delta_vs_identity": state["b0"] - score,
        "delta_vs_e3": state["e3"] - score,
        "delta_vs_r1": state["r1"] - score,
        "delta_vs_oracle": state["oracle"] - score,
        "identity_brier": state["b0"],
        "e3_brier": state["e3"],
        "r1_brier": state["r1"],
        "oracle_brier": state["oracle"],
        "oracle_meta": state["oracle_meta"],
        "audit": _audit(edits, state["pack"], applied),
        "label": "non-confirmatory",
    }


def _planted(edits) -> dict:
    data = planted_dataset()
    train = data["lineage"] == "L2"
    hold = data["lineage"] == "L4"
    frame = __import__("pandas").DataFrame(data["features"])
    frame["gene"] = frame["feature_id"].str.split(":").str[0]
    frame["gene_class"] = "study_gene"
    frame["consequence"] = frame["consequences"].str[0]
    frame["grade_after_rules"] = frame["grade_after_rules"].str[0]
    for column in ("blosum62", "rrdr_codon_distance", "pocket_distance_angstrom"):
        frame[column] = np.nan
    beta, _ = _fit(data["X"][train], data["y"][train], {"C": 1.0, "l1_ratio": 0.5, "max_iter": 200, "tol": 0.001, "seed": 20261110}, [], where="s5")
    pack = editor_pack(frame, source_statistics(data["X"][train], data["y"][train], data["lineage"][train], beta, frame))
    block_ids = frame["block_id"].astype(str).tolist()
    protected = set(frame.loc[frame["protected"], "block_id"].astype(str))
    allowed = COMMON.by_block(pack)
    applied = apply_proposal(beta, block_ids, protected, edits, data["X"][train], {"B": 10, "kappa": 0.25}, allowed)
    changed = {edit["block_id"] for edit in applied["accepted"] if edit.get("scale", 1.0) != 1.0}
    flagged_neutral = int("B2" in changed)
    flagged_genuine = int("B3" in changed)
    base = _probs(data["X"][train], data["y"][train], data["X"][hold], beta)
    edited = _probs(data["X"][train], data["y"][train], data["X"][hold], applied["beta"])
    return {
        "changed_blocks": sorted(changed),
        "protected_changed": "B1" in changed,
        "selectivity": selectivity(flagged_neutral, 1, flagged_genuine, 1),
        "delta_brier_vs_identity": float(brier(data["y"][hold], base) - brier(data["y"][hold], edited)),
        "label": "synthetic, non-confirmatory",
    }


def main() -> None:
    study = yaml.safe_load((ROOT / "config" / "study.yaml").read_text(encoding="utf-8"))
    run0 = _load("fold_L4/RIF/L2/L", 0)
    run1 = _load("fold_L4/RIF/L2/L", 1)
    parsed0, err0 = parse_edit_json(run0["response"])
    parsed1, err1 = parse_edit_json(run1["response"])
    agreement = {
        "prompt_id": "fold_L4/RIF/L2/L",
        "raw_sha256_equal": run0["response_sha256"] == run1["response_sha256"],
        "parsed_edits_equal": parsed0 == parsed1,
        "run0_sha256": run0["response_sha256"],
        "run1_sha256": run1["response_sha256"],
        "parse_errors": [err0, err1],
        "note": "A second reasoning pass, not a bit-exact sampler rerun. The primary score uses run 0 only.",
    }
    targets = []
    for drug in ("RIF", "INH"):
        pilot = json.loads((ROOT / "outputs" / "stage3" / "pilot_fold_L4.json").read_text(encoding="utf-8"))
        e3_point = pilot["drugs"][drug]["primary"]["E3"]["selected"]
        shared = prepare_drug(drug, "L4", study)
        names = sorted({item["prompt_id"].split("/")[2] for item in json.loads((ROOT / "outputs" / "stage4" / "prompt_manifest.json").read_text())["prompts"] if item["prompt_id"].startswith(f"fold_L4/{drug}/")})
        for name in names:
            print("score", drug, name, flush=True)
            state = _score_target(shared, study, drug, name, e3_point)
            # The helper above mis-indexed the oracle. Replace it.
            best = _best_oracle(state)
            state["oracle"] = best["brier"]
            state["oracle_meta"] = best["meta"]
            arms = {}
            for arm in ("L", "X1"):
                record = _load(f"fold_L4/{drug}/{name}/{arm}", 0)
                edits, error = parse_edit_json(record["response"])
                if edits is None:
                    edits = []
                arms[arm] = _apply_arm(state, edits)
                arms[arm]["parse_error"] = error
                arms[arm]["repairs"] = 0
                arms[arm]["response_sha256"] = record["response_sha256"]
                arms[arm]["prompt_sha256"] = record["prompt_sha256"]
            targets.append({"drug": drug, "lineage": name, "arms": arms, "baselines": {
                "identity": state["b0"], "e3": state["e3"], "r1": state["r1"], "oracle": state["oracle"], "oracle_meta": state["oracle_meta"],
            }})
    planted = {}
    for arm in ("L", "X1"):
        record = _load(f"synthetic/S5/{arm}", 0)
        edits, error = parse_edit_json(record["response"])
        planted[arm] = _planted(edits or [])
        planted[arm]["parse_error"] = error
        planted[arm]["response_sha256"] = record["response_sha256"]
    report = {
        "label": "DEV-ONLY, descriptive, non-confirmatory",
        "sealed_files_opened": False,
        "primary_run": 0,
        "editor": "Grok 4.7",
        "training_cutoff": "UNVERIFIED",
        "budget_b": 10,
        "kappa": 0.25,
        "determinism": agreement,
        "pseudo_targets": targets,
        "s5_planted": planted,
        "s4": {
            "status": "not_run",
            "reason": "S4 is valid only if the model cut-off is before 30 Oct 2026. The Grok cut-off is UNVERIFIED, so the condition cannot be met. The 2nd-edition catalogue file was not fetched.",
        },
    }
    path = ROOT / "outputs" / "stage4" / "llm_descriptive.json"
    path.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(path)


def _best_oracle(state) -> dict:
    X = state["X"]
    y = state["y"]
    train = state["train"]
    val = state["val"]
    beta = state["beta"]
    best_gain = None
    best_beta = beta
    meta = None
    for kappa in (0.1, 0.25, 0.5):
        path = oracle_path(
            X[train], y[train], X[val], y[val], beta, state["block_ids"], state["protected"],
            kappa=float(kappa), max_edits=20, block_scales=state["allowed"],
        )
        for budget in (5, 10, 20):
            gain = float(path["at_budget"][str(budget)]["delta_brier"])
            if best_gain is None or gain > best_gain:
                steps = [step for step in path["steps"] if step["edits"] <= budget]
                trial = _replay(beta, _groups(state["block_ids"]), steps)
                # Rescore with the same source-intercept rule used for the other arms.
                score = float(brier(y[val], _probs(X[train], y[train], X[val], trial)))
                best_gain = gain
                best_beta = trial
                meta = {"kappa": kappa, "budget": budget, "path_delta_brier": gain, "rescored_brier": score}
    return {"brier": float(brier(y[val], _probs(X[train], y[train], X[val], best_beta))), "meta": meta}


if __name__ == "__main__":
    main()
