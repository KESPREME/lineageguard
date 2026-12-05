"""Study B dev pilot. Refuses to score anything until freeze1-rc2 exists.

F1 is an intercept fit on the support only. It is not overwritten by P_k.
B0 and the edited arms are scored after P_k: the source coefficients, or the
edited coefficients, with an intercept refit on the source rows plus the support.
The greedy oracle searches with the source intercept, then the winning edits
are replayed and scored under P_k. The threshold stays the source threshold.
"""

from __future__ import annotations

import json
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from editors.action_space import ActionSpace  # noqa: E402
from editors.grid import apply_proposal  # noqa: E402
from eval.metrics import brier  # noqa: E402
from pilot.diagnostics import oracle_path  # noqa: E402
from postprocess.intercept import refit_intercept  # noqa: E402
from scripts.stage2_bootstrap import _groups, _replay  # noqa: E402
from scripts.stage3_pilot import _propose, prepare_drug  # noqa: E402
from scripts.stage3_u3 import _split_layout  # noqa: E402
from studyb.arms import pk_intercept, predict, ridge_toward  # noqa: E402
from studyb.sampler import draw_support, neighbour_blocks, query_rows  # noqa: E402
from studyb.veto import ap11_call, hierarchical_room, mean, room_for_targets, sd, seed_count  # noqa: E402

BLOCKS = ROOT / "outputs" / "stage2" / "blocks_marin_rlc_plus_drug_loci.tsv"
COMMON = ActionSpace()


def _require_tag() -> str:
    found = subprocess.run(["git", "rev-parse", "freeze1-rc2"], cwd=ROOT, capture_output=True, text=True)
    if found.returncode != 0:
        raise SystemExit("Refusing: freeze1-rc2 does not exist, so no Study B number is computed.")
    return found.stdout.strip()


def _blocks_for(shared: dict) -> tuple[np.ndarray, dict[str, str]]:
    source = shared["source"].set_index("UNIQUEID")
    ids = shared["built"]["sample_ids"]
    accessions = source.loc[ids, "run_accession"].astype(str).to_numpy()
    table = pd.read_csv(BLOCKS, sep="\t", dtype=str)
    by_acc = table.drop_duplicates("accession").set_index("accession")
    block12 = np.array([str(by_acc["block_12"].get(item, f"missing-{item}")) for item in accessions], dtype=object)
    mapping = {str(row.block_12): str(row.block_25) for row in by_acc.itertuples()}
    for item in accessions:
        if item not in by_acc.index:
            mapping[f"missing-{item}"] = f"missing-{item}"
    return block12, mapping


def _eligible(held_out: str, drug: str) -> set[str]:
    """Same ≥100 resistant 12-SNP-block rule. Recomputed from the block table.

    Separate count files exist for fold_L4 only. Fold_L2 and fold_L3 are
    counted here from the source labels and the Marin block table.
    """
    from data_build.folds import load_source
    from scripts.stage3_u3 import _resistant_blocks

    source = load_source(drug, held_out)
    table = pd.read_csv(BLOCKS, sep="\t", dtype=str)
    counts = _resistant_blocks(source, table)
    return {name for name, row in counts["by_lineage"].items() if int(row["resistant_12snp_blocks"]) >= 100}


def _e3_point(held_out: str, drug: str) -> dict:
    pilot = json.loads((ROOT / "outputs" / "stage3" / f"pilot_fold_{held_out}.json").read_text(encoding="utf-8"))
    return pilot["drugs"][drug]["primary"]["E3"]["selected"]


def _score_query(Xq, yq, beta, intercept) -> tuple[float, np.ndarray]:
    probability = predict(Xq, beta, intercept)
    error = (probability - yq) ** 2
    return float(error.mean()), error


def _one_target(shared, study, drug, held_out, lineage_name, seeds, spec, e3_point) -> dict:
    y = shared["y"]
    lineage = shared["lineage"]
    val = np.flatnonzero(lineage == lineage_name)
    train = np.flatnonzero(lineage != lineage_name)
    X, features, beta, pack = _split_layout(shared, train, lineage, y, f"B {drug} {held_out} {lineage_name}")
    block_ids = features["block_id"].astype(str).tolist()
    protected_cols = features["protected"].to_numpy(dtype=bool)
    protected_blocks = set(features.loc[features["protected"], "block_id"].astype(str))
    allowed = COMMON.by_block(pack)
    sample_blocks, block25 = _blocks_for(shared)
    target_blocks = sample_blocks[val]
    y_val = y[val]
    lambdas = [float(item) for item in spec["lambda_grid"]]
    draws = []
    redraws = []
    for seed in seeds:
        try:
            drawn = draw_support(target_blocks, y_val, n=int(spec["_n"]), seed=int(seed))
        except RuntimeError as exc:
            redraws.append({"seed": int(seed), "error": str(exc)})
            continue
        support_local = drawn["support_rows"]
        excluded = neighbour_blocks(drawn["support_blocks"], block25)
        query_local = query_rows(target_blocks, np.ones(len(val), dtype=bool), excluded)
        redraws.append({"seed": int(seed), "redraw_rate": drawn["redraw_rate"], "attempts": drawn["attempts"], "query_n": int(len(query_local))})
        if len(query_local) == 0:
            continue
        support = val[support_local]
        query = val[query_local]
        yq = y[query]
        Xs, ys = X[support], y[support]
        Xq = X[query]
        b0_intercept = pk_intercept(X[train], y[train], Xs, ys, beta)
        b0, se_b0 = _score_query(Xq, yq, beta, b0_intercept)
        f1_intercept = float(refit_intercept(Xs @ beta, ys))
        f1, se_f1 = _score_query(Xq, yq, beta, f1_intercept)
        by_lambda = {}
        for lam in lambdas:
            f2_beta = ridge_toward(Xs, ys, beta, beta, protected_cols, lam, steps=int(spec["f2_newton_steps"]))
            f3_beta = ridge_toward(Xs, ys, beta, beta, protected_cols, lam, steps=int(spec["f3_newton_steps"]))
            proposal = _propose(pack, study["editor"]["e3"], e3_point)
            edited = apply_proposal(beta, block_ids, protected_blocks, proposal, X[train], e3_point, allowed)["beta"]
            f4_beta = ridge_toward(Xs, ys, beta, edited, protected_cols, lam, steps=1)
            by_lambda[str(lam)] = {
                "f2": _score_query(Xq, yq, f2_beta, pk_intercept(X[train], y[train], Xs, ys, f2_beta)),
                "f3": _score_query(Xq, yq, f3_beta, pk_intercept(X[train], y[train], Xs, ys, f3_beta)),
                "f4": _score_query(Xq, yq, f4_beta, pk_intercept(X[train], y[train], Xs, ys, f4_beta)),
                "f4_beta": f4_beta,
            }
        best_gain = None
        best_steps = None
        for kappa in spec["oracle_kappas"]:
            path = oracle_path(
                X[train], y[train], Xq, yq, beta, block_ids, protected_blocks,
                kappa=float(kappa), max_edits=20, block_scales=allowed,
            )
            for budget in spec["oracle_budgets"]:
                gain = float(path["at_budget"][str(int(budget))]["delta_brier"])
                if best_gain is None or gain > best_gain:
                    best_gain = gain
                    best_steps = [step for step in path["steps"] if step["edits"] <= int(budget)]
        oracle_beta = _replay(beta, _groups(block_ids), best_steps)
        oracle_brier, se_oracle = _score_query(Xq, yq, oracle_beta, pk_intercept(X[train], y[train], Xs, ys, oracle_beta))
        f5_path = oracle_path(
            X[train], y[train], Xs, ys, beta, block_ids, protected_blocks,
            kappa=0.5, max_edits=20, block_scales=allowed,
        )
        f5_steps = [step for step in f5_path["steps"] if step["edits"] <= 20]
        f5_beta = _replay(beta, _groups(block_ids), f5_steps)
        f5, _se_f5 = _score_query(Xq, yq, f5_beta, pk_intercept(X[train], y[train], Xs, ys, f5_beta))
        draws.append(
            {
                "seed": int(seed),
                "n_support": int(len(support)),
                "n_query": int(len(query)),
                "query_blocks": sample_blocks[query].astype(str).tolist(),
                "b0": b0,
                "f1": f1,
                "f5": f5,
                "oracle": oracle_brier,
                "se_b0": se_b0,
                "se_f1": se_f1,
                "se_oracle": se_oracle,
                "by_lambda": {
                    key: {"f2": value["f2"][0], "f3": value["f3"][0], "f4": value["f4"][0], "se_f4": value["f4"][1], "se_f2": value["f2"][1]}
                    for key, value in by_lambda.items()
                },
                "protected_unchanged": bool(np.allclose(oracle_beta[protected_cols], beta[protected_cols])),
            }
        )
    return {"lineage": lineage_name, "n_target": int(len(val)), "draws": draws, "draw_log": redraws}


def _select_lambda(targets: list[dict], lambdas: list[float]) -> str:
    best_key = str(lambdas[0])
    best_value = None
    for lam in lambdas:
        key = str(lam)
        values = [draw["by_lambda"][key]["f2"] for target in targets for draw in target["draws"]]
        value = mean(values)
        if value is None:
            continue
        if best_value is None or value < best_value:
            best_value = value
            best_key = key
    return best_key


def _arm_delta(draws: list[dict], key: str, lam: str | None = None) -> list[float]:
    out = []
    for draw in draws:
        if key in ("f2", "f4"):
            arm = draw["by_lambda"][lam][key]
        else:
            arm = draw[key]
        out.append(float(draw["b0"] - arm))
    return out


def _summarise_arm(values: list[float]) -> dict:
    arr = np.asarray(values, dtype=float)
    return {
        "n_draws": int(len(arr)),
        "mean_delta": None if len(arr) == 0 else float(arr.mean()),
        "sd": sd(values),
        "iqr": None if len(arr) == 0 else float(np.quantile(arr, 0.75) - np.quantile(arr, 0.25)),
        "p10": None if len(arr) == 0 else float(np.quantile(arr, 0.10)),
        "p90": None if len(arr) == 0 else float(np.quantile(arr, 0.90)),
        "fraction_positive": None if len(arr) == 0 else float(np.mean(arr > 0)),
    }


def run() -> None:
    tag = _require_tag()
    study = yaml.safe_load((ROOT / "config" / "study.yaml").read_text(encoding="utf-8"))
    spec = yaml.safe_load((ROOT / "config" / "studyB.yaml").read_text(encoding="utf-8"))
    seeds_doc = yaml.safe_load((ROOT / "config" / "studyB_seeds.yaml").read_text(encoding="utf-8"))
    report = {
        "tag": tag,
        "sealed_files_opened": False,
        "lk_ran": False,
        "lambda_selection": "one lambda per fold and drug, minimising mean F2 query Brier on the same draws that are scored; optimistic for F2; F3 and F4 use that lambda",
        "f1_definition": "source coefficients with an intercept fit on the support only; not P_k",
        "drugs": {},
    }
    for drug in ("RIF", "INH"):
        drug_report = {"folds": {}, "timing": {}}
        counted = False
        n_seeds = 50
        for held_out in ("L4", "L2", "L3"):
            eligible = sorted(_eligible(held_out, drug))
            if not counted:
                probe = prepare_drug(drug, held_out, study)
                spec["_n"] = 50
                started = time.process_time()
                _one_target(probe, study, drug, held_out, eligible[0], [seeds_doc["n50"][0]], spec, _e3_point(held_out, drug))
                elapsed = time.process_time() - started
                n_targets = sum(len(_eligible(fold, drug)) for fold in ("L4", "L2", "L3"))
                n_seeds = seed_count(elapsed, n_targets)
                drug_report["timing"] = {
                    "seconds_for_one_draw_process_time": elapsed,
                    "projected_hours_for_50_seeds_both_sizes": elapsed * n_targets * 2 * 50 / 3600.0,
                    "seeds_used": n_seeds,
                    "n_targets": n_targets,
                }
                counted = True
                print(drug, "seeds", n_seeds, "one_draw_s", round(elapsed, 1), flush=True)
            shared = prepare_drug(drug, held_out, study)
            e3_point = _e3_point(held_out, drug)
            fold_report = {"eligible": eligible, "sizes": {}}
            for n_name, n_value, seed_key in (("n50", 50, "n50"), ("n20", 20, "n20")):
                spec["_n"] = n_value
                targets = []
                for lineage_name in eligible:
                    print(drug, held_out, lineage_name, n_name, flush=True)
                    targets.append(_one_target(shared, study, drug, held_out, lineage_name, seeds_doc[seed_key][:n_seeds], spec, e3_point))
                lam = _select_lambda(targets, [float(item) for item in spec["lambda_grid"]])
                per_target = []
                arms = {name: [] for name in ("f1", "f2", "f4", "f5", "oracle")}
                room_draws = []
                weights = []
                serialised = []
                for target in targets:
                    deltas = _arm_delta(target["draws"], "oracle")
                    per_target.append({"lineage": target["lineage"], "mean_h_oracle": mean(deltas), "n_draws": len(target["draws"])})
                    for name in arms:
                        arms[name].extend(_arm_delta(target["draws"], name, lam))
                    if n_name == "n50" and target["draws"]:
                        stored = []
                        for draw in target["draws"]:
                            stored.append(
                                {
                                    "query_blocks": draw["query_blocks"],
                                    "se_f4": draw["by_lambda"][lam]["se_f4"],
                                    "se_oracle": draw["se_oracle"],
                                }
                            )
                        room_draws.append(hierarchical_room(stored, int(spec["bootstrap_replicates"]), int(spec["bootstrap_seed"])))
                        weights.append(float(np.mean([draw["n_query"] for draw in target["draws"]])))
                    serialised.append(
                        {
                            "lineage": target["lineage"],
                            "n_target": target["n_target"],
                            "n_valid_draws": len(target["draws"]),
                            "mean_h_oracle": mean(deltas),
                            "draw_log": target["draw_log"],
                            "protected_unchanged": all(draw["protected_unchanged"] for draw in target["draws"]),
                        }
                    )
                fold_report["sizes"][n_name] = {
                    "lambda": lam,
                    "pseudo_targets": serialised,
                    "h_oracle_means": per_target,
                    "arms": {name: _summarise_arm(values) for name, values in arms.items()},
                }
            fold_report["room"] = room_for_targets(room_draws, weights)
            drug_report["folds"][held_out] = fold_report
        means = [
            row["mean_h_oracle"]
            for fold in drug_report["folds"].values()
            for row in fold["sizes"]["n50"]["h_oracle_means"]
            if row["mean_h_oracle"] is not None
        ]
        drug_report["ap11"] = ap11_call(means, 0.005)
        report["drugs"][drug] = drug_report
    path = ROOT / "outputs" / "stage4" / "studyB_veto.json"
    path.parent.mkdir(parents=True, exist_ok=True)

    def convert(value):
        if isinstance(value, np.ndarray):
            return value.tolist()
        if isinstance(value, (np.floating, np.integer)):
            return value.item()
        raise TypeError(type(value))

    path.write_text(json.dumps(report, indent=2, default=convert) + "\n", encoding="utf-8")
    print(path)


if __name__ == "__main__":
    run()
