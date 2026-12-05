"""Study D dev run. Reads no sealed file and writes no per-isolate row.

``packs`` builds the seed-0 editor packs and stops.
``score`` requires those packs' response files, then scores seeds 1..20.
"""

from __future__ import annotations

import copy
import json
import os
import pickle
import subprocess
import sys
import warnings
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "1")

import numpy as np
import yaml
from sklearn.exceptions import ConvergenceWarning
from sklearn.isotonic import IsotonicRegression
from sklearn.linear_model import LogisticRegression

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from core.hashing import sha256_json  # noqa: E402
from core.paths import RAW  # noqa: E402
from core.timeutil import now_stamps  # noqa: E402
from data_build.dedup import deduplicate  # noqa: E402
from data_build.io_tables import read_table  # noqa: E402
from data_build.labels import build_labels  # noqa: E402
from editors.action_space import ActionSpace  # noqa: E402
from editors.deterministic import propose_e1, propose_e2, propose_e3  # noqa: E402
from editors.grid import apply_proposal, attenuation_grid, e3_grid  # noqa: E402
from eval.metrics import brier  # noqa: E402
from eval.studyd import (  # noqa: E402
    apply_block_multipliers,
    bootstrap_intervals,
    choose_candidate,
    clears_bar,
    cv_brier_ece,
    cv_folds,
    museamr_frozen_head,
    predict_with_intercept,
    sample_k,
    tost_equivalent,
)
from features.catalogue import load_graded_list_named  # noqa: E402
from features.pack import editor_pack, source_statistics  # noqa: E402
from features.who_map import load_genome, map_catalogue, token_grade_lookup  # noqa: E402
from editors.contract import validate_and_apply  # noqa: E402
from models.logistic import fit_logistic  # noqa: E402
from postprocess.intercept import sigmoid  # noqa: E402
from scripts.stage2_pilot import _mutations  # noqa: E402
from scripts.stage6_screen import _genes_and_loci, _prepare_source  # noqa: E402

OUT = ROOT / "outputs" / "stage7"
CACHE = Path("/tmp/studyd_cache")
COMMON = ActionSpace()
BASELINES = (
    "identity",
    "retrain_source_plus_k",
    "warm_start_k",
    "importance_reweight",
    "platt_k",
    "isotonic_k",
    "museamr_frozen_head",
    "E1",
    "E2",
    "E3",
    "E4",
    "E5",
)


def _require_plan() -> dict:
    tags = subprocess.check_output(["git", "tag", "--list", "studyd-plan"], cwd=ROOT, text=True).strip()
    if tags != "studyd-plan":
        raise SystemExit("Refusing: tag studyd-plan is missing. No Study D fit is started.")
    return yaml.safe_load((ROOT / "config" / "studyd.yaml").read_text(encoding="utf-8"))


def _fit_classifier(X: np.ndarray, y: np.ndarray, fit_kwargs: dict, sample_weight: np.ndarray | None = None) -> LogisticRegression:
    clf = LogisticRegression(
        solver="saga",
        l1_ratio=float(fit_kwargs["l1_ratio"]),
        C=float(fit_kwargs["C"]),
        max_iter=int(fit_kwargs["max_iter"]),
        tol=float(fit_kwargs["tol"]),
        random_state=int(fit_kwargs["seed"]),
        fit_intercept=True,
    )
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", category=ConvergenceWarning)
        warnings.filterwarnings("ignore", message=".*penalty.*deprecated.*")
        if sample_weight is None:
            clf.fit(X, y)
        else:
            clf.fit(X, y, sample_weight=sample_weight)
    return clf


def _rng(fold: str, lineage: str, k: int, seed_index: int) -> np.random.Generator:
    codes = {"L1": 1, "L2": 2, "L3": 3, "L4": 4}
    return np.random.default_rng(np.random.SeedSequence([20261111, seed_index, k, codes[fold], codes[lineage]]))


def _block_sets(pack: list[dict]) -> tuple[set[str], set[str], set[str]]:
    protected = {row["block_id"] for row in pack if row["protected"]}
    ahpc = {row["block_id"] for row in pack if any(gene.lower() == "ahpc" for gene in row["genes"])}
    grade45 = set()
    for row in pack:
        grades = {str(grade) for grade in row["grade_after_rules"]}
        if grades and grades <= {"4", "5"}:
            grade45.add(row["block_id"])
    return protected, ahpc, grade45


def _k_block_stats(X_k: np.ndarray, y_k: np.ndarray, block_ids: list[str]) -> dict[str, dict]:
    stats = {}
    for block in sorted(set(block_ids)):
        columns = [index for index, name in enumerate(block_ids) if name == block]
        carriers = np.any(X_k[:, columns] > 0, axis=1)
        n_carriers = int(carriers.sum())
        resistant = int(y_k[carriers].sum()) if n_carriers else 0
        stats[block] = {"k_carriers": n_carriers, "k_resistant": resistant}
    return stats


def _editor_rows(pack: list[dict], k_stats: dict[str, dict], limit: int) -> list[dict]:
    rows = []
    for row in pack:
        stats = k_stats[row["block_id"]]
        rows.append(
            {
                "block_id": row["block_id"],
                "protected": row["protected"],
                "ahpc": any(gene.lower() == "ahpc" for gene in row["genes"]),
                "grade_after_rules": row["grade_after_rules"],
                "consequences": row["consequences"],
                "genes": row["genes"],
                "beta_sum": row["beta_sum"],
                "source_carriers": row["carriers"],
                "source_resistant": row["carrier_resistant"],
                "k_carriers": stats["k_carriers"],
                "k_resistant": stats["k_resistant"],
            }
        )
    rows.sort(key=lambda item: (-item["k_resistant"], -item["source_resistant"], item["block_id"]))
    return rows[:limit]


def _prepare_targets(plan: dict) -> list[dict]:
    study = yaml.safe_load((ROOT / "config" / "study.yaml").read_text(encoding="utf-8"))
    classes = yaml.safe_load((ROOT / "config" / "gene_classes.yaml").read_text(encoding="utf-8"))
    gene_classes = {name: spec["gene_class"] for name, spec in classes["classes"].items()}
    inventory = json.loads((ROOT / "outputs" / "stage6" / "inventory.json").read_text(encoding="utf-8"))
    screen = yaml.safe_load((ROOT / "config" / "stage6_screen.yaml").read_text(encoding="utf-8"))
    phenotypes = read_table(RAW / "cryptic" / "UKMYC_PHENOTYPES.parquet")
    plates = read_table(RAW / "cryptic" / "UKMYC_PLATES.parquet")
    genomes = read_table(RAW / "cryptic" / "GENOMES.parquet")
    wgs = read_table(RAW / "cryptic" / "WGS_SAMPLES.parquet")
    genome = load_genome(RAW / "cryptic" / "NC_000962.3.fasta")
    entry = inventory["drugs"]["EMB"]
    genes, loci = _genes_and_loci(entry)
    labels, _ = build_labels(phenotypes, plates, genomes, "EMB", float(screen["ecoff_mg_l"]["EMB"]))
    cohort, _ = deduplicate(labels, wgs)
    catalogue = load_graded_list_named(RAW / "who" / "web_annex_b.bin", {"Ethambutol": "EMB"})
    mapped = map_catalogue(catalogue, _mutations(genes, set(cohort["UNIQUEID"].astype(str))), loci, genome)
    grades, _conflicts = token_grade_lookup(mapped["rows"], catalogue)
    wanted = [(row["fold"], row["lineage"], False) for row in plan["confirmatory_targets"]]
    wanted += [(row["fold"], row["lineage"], True) for row in plan["descriptive_targets"]["rows"]]
    by_fold: dict[str, list] = {}
    for fold, lineage, descriptive in wanted:
        by_fold.setdefault(fold, []).append((lineage, descriptive))
    prepared = []
    for fold, lineages in by_fold.items():
        print("prepare", fold, flush=True)
        shared = _prepare_source(cohort, grades, genes, loci, genome, study, gene_classes, fold)
        y = shared["y"]
        lineage_codes = shared["lineage"]
        for lineage, descriptive in lineages:
            val = np.flatnonzero(lineage_codes == lineage)
            train = np.flatnonzero(lineage_codes != lineage)
            if np.any(lineage_codes[train] == fold):
                raise RuntimeError("Source train contains the outer held-out lineage.")
            matrix = shared["X"]
            keep_columns = matrix[train].sum(axis=0) >= int(shared["min_carriers"])
            if not np.any(keep_columns):
                keep_columns = np.ones(matrix.shape[1], dtype=bool)
            X = matrix[:, keep_columns]
            features = shared["features"].iloc[np.flatnonzero(keep_columns)].reset_index(drop=True)
            clf = _fit_classifier(X[train], y[train], shared["fit_kwargs"])
            beta = clf.coef_.ravel().astype(float)
            stats = source_statistics(X[train], y[train], lineage_codes[train], beta, features)
            pack = editor_pack(features, stats)
            protected, ahpc, grade45 = _block_sets(pack)
            prepared.append(
                {
                    "fold": fold,
                    "lineage": lineage,
                    "descriptive": descriptive,
                    "X": X,
                    "y": y,
                    "train": train,
                    "val": val,
                    "beta": beta,
                    "intercept": float(clf.intercept_[0]),
                    "clf": clf,
                    "features": features,
                    "pack": pack,
                    "block_ids": features["block_id"].astype(str).tolist(),
                    "protected": protected,
                    "ahpc": ahpc,
                    "grade45": grade45,
                    "fit_kwargs": shared["fit_kwargs"],
                    "e3_config": study["editor"]["e3"],
                    "e1_difference": float(study["editor"]["e1_lineage_difference_min"]),
                }
            )
            print(" target", lineage, "n", len(val), "p", X.shape[1], flush=True)
    return prepared


def _write_packs(plan: dict, prepared: list[dict]) -> None:
    prompt_dir = OUT / "prompts"
    prompt_dir.mkdir(parents=True, exist_ok=True)
    system = (ROOT / "config" / "prompts" / "studyd_system.txt").read_text(encoding="utf-8")
    manifest = []
    for item in prepared:
        y_val = item["y"][item["val"]]
        for k in plan["k"]:
            chosen = sample_k(y_val, int(k), _rng(item["fold"], item["lineage"], int(k), 0))
            rows_k = item["val"][chosen]
            stats = _k_block_stats(item["X"][rows_k], item["y"][rows_k], item["block_ids"])
            pack_rows = _editor_rows(item["pack"], stats, int(plan["editor"]["max_blocks_in_pack"]))
            payload = {
                "drug": "EMB",
                "fold": item["fold"],
                "target": item["lineage"],
                "k": int(k),
                "system": system.strip(),
                "blocks": pack_rows,
            }
            name = f"EMB_{item['fold']}_{item['lineage']}_k{k}"
            path = prompt_dir / f"{name}.json"
            path.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
            manifest.append({"id": name, "sha256": sha256_json(payload), "bytes": path.stat().st_size})
            print("pack", name, flush=True)
    (prompt_dir / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")


def _load_edits(name: str, limit: int) -> list[dict]:
    path = OUT / "grok_responses" / f"{name}.json"
    if not path.is_file():
        raise SystemExit(f"Refusing: {path.relative_to(ROOT)} is missing.")
    payload = json.loads(path.read_text(encoding="utf-8"))
    edits = payload.get("edits", [])
    if len(edits) > limit:
        raise SystemExit(f"Refusing: {name} has more than {limit} edits.")
    return edits


def _grid_betas(item: dict, points, propose) -> list[tuple[dict, np.ndarray]]:
    """Coefficient vectors do not depend on the k draw. Inner CV does."""
    allowed = COMMON.by_block(item["pack"])
    rows = []
    for point in points:
        proposal = propose(point)
        result = apply_proposal(
            item["beta"], item["block_ids"], item["protected"], proposal, item["X"][item["train"]], point, allowed
        )
        rows.append((point, result["beta"]))
    return rows


def _select_grid(item: dict, candidates: list[tuple[dict, np.ndarray]], X_k, y_k, folds) -> tuple[dict, np.ndarray]:
    scored = []
    for point, beta in candidates:
        mean_brier, mean_ece = cv_brier_ece(beta, X_k, y_k, folds)
        scored.append((mean_brier, mean_ece, point, beta))
    scored.sort(key=lambda row: (row[0], str(row[2].get("name"))))
    best = scored[0]
    probability = predict_with_intercept(
        item["X"][item["train"]], item["y"][item["train"]], item["X"][item["eval"]], best[3]
    )
    return {"name": best[2].get("name"), "cv_brier": best[0], "cv_ece": best[1], "point": best[2], "beta": best[3]}, probability


def _attach_grids(item: dict) -> None:
    item["e1_grid"] = _grid_betas(
        item,
        attenuation_grid(),
        lambda point: []
        if point.get("identity")
        else propose_e1(item["pack"], difference_min=item["e1_difference"], multiplier=float(point["multiplier"])),
    )
    item["e2_grid"] = _grid_betas(
        item,
        attenuation_grid(),
        lambda point: [] if point.get("identity") else propose_e2(item["pack"], multiplier=float(point["multiplier"])),
    )

    def _e3(point):
        if point.get("identity"):
            return []
        return propose_e3(
            item["pack"],
            item["e3_config"],
            threshold=point.get("threshold"),
            multiplier=point.get("multiplier"),
            group3_threshold=point.get("group3_threshold"),
            group3_multiplier=point.get("group3_multiplier"),
        )

    item["e3_propose"] = _e3
    item["e3_grid"] = _grid_betas(item, e3_grid(), _e3)


def _brier_on(y: np.ndarray, probability: np.ndarray) -> float:
    return float(brier(y, probability))


def _score_one(plan: dict, item: dict, k: int, seed_index: int, edits: list[dict]) -> dict:
    y_val = item["y"][item["val"]]
    chosen = sample_k(y_val, k, _rng(item["fold"], item["lineage"], k, seed_index))
    rows_k = item["val"][chosen]
    eval_mask = np.ones(len(item["val"]), dtype=bool)
    eval_mask[chosen] = False
    rows_eval = item["val"][eval_mask]
    item = dict(item)
    item["eval"] = rows_eval
    X_k = item["X"][rows_k]
    y_k = item["y"][rows_k]
    y_eval = item["y"][rows_eval]
    folds = cv_folds(y_k, cap=int(plan["editor"]["cv_splits_cap"]), seed=20261111 + seed_index)
    identity_p = predict_with_intercept(item["X"][item["train"]], item["y"][item["train"]], item["X"][rows_eval], item["beta"])
    scores = {"identity": _brier_on(y_eval, identity_p)}
    both = np.concatenate([item["train"], rows_k])
    beta_re, intercept_re = fit_logistic(item["X"][both], item["y"][both], **item["fit_kwargs"])
    scores["retrain_source_plus_k"] = _brier_on(y_eval, sigmoid(intercept_re + item["X"][rows_eval] @ beta_re))
    fine = copy.deepcopy(item["clf"])
    fine.warm_start = True
    fine.max_iter = int(np.max(fine.n_iter_)) + int(item["fit_kwargs"]["max_iter"])
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", category=ConvergenceWarning)
        fine.fit(X_k, y_k)
    scores["warm_start_k"] = _brier_on(y_eval, fine.predict_proba(item["X"][rows_eval])[:, 1])
    y_train = item["y"][item["train"]]
    p_k = float(y_k.mean())
    p_s = float(y_train.mean())
    weights = np.ones(len(y_train), dtype=float)
    if 0.0 < p_s < 1.0:
        weights[y_train == 1] = p_k / p_s
        weights[y_train == 0] = (1.0 - p_k) / (1.0 - p_s)
    weights *= len(weights) / weights.sum()
    weighted = _fit_classifier(item["X"][item["train"]], y_train, item["fit_kwargs"], sample_weight=weights)
    scores["importance_reweight"] = _brier_on(y_eval, weighted.predict_proba(item["X"][rows_eval])[:, 1])
    scores["museamr_frozen_head"] = _brier_on(y_eval, museamr_frozen_head(X_k, y_k, item["X"][rows_eval], item["beta"]))
    source_p_k = predict_with_intercept(item["X"][item["train"]], y_train, X_k, item["beta"])
    source_p_eval = identity_p
    logit = np.log(np.clip(source_p_k, 1e-6, 1 - 1e-6) / np.clip(1 - source_p_k, 1e-6, 1 - 1e-6))
    beta_p, intercept_p = fit_logistic(logit.reshape(-1, 1), y_k, **item["fit_kwargs"])
    logit_eval = np.log(np.clip(source_p_eval, 1e-6, 1 - 1e-6) / np.clip(1 - source_p_eval, 1e-6, 1 - 1e-6))
    scores["platt_k"] = _brier_on(y_eval, sigmoid(intercept_p + logit_eval * beta_p[0]))
    iso = IsotonicRegression(y_min=0.0, y_max=1.0, increasing=True, out_of_bounds="clip")
    try:
        iso.fit(source_p_k, y_k)
        scores["isotonic_k"] = _brier_on(y_eval, iso.predict(source_p_eval))
    except ValueError:
        scores["isotonic_k"] = scores["identity"]
    if folds is None:
        for name in ("E1", "E2", "E3", "E4", "E5", "editor"):
            scores[name] = scores["identity"]
        return {"scores": scores, "editor": {"decision": "no_edit", "reason": "cv_unavailable"}, "n_eval": int(len(rows_eval))}
    e1_meta, e1_p = _select_grid(item, item["e1_grid"], X_k, y_k, folds)
    scores["E1"] = _brier_on(y_eval, e1_p)
    _e2_meta, e2_p = _select_grid(item, item["e2_grid"], X_k, y_k, folds)
    scores["E2"] = _brier_on(y_eval, e2_p)
    e3_meta, e3_p = _select_grid(item, item["e3_grid"], X_k, y_k, folds)
    scores["E3"] = _brier_on(y_eval, e3_p)
    edited_blocks = sorted(
        {
            item["block_ids"][index]
            for index in range(len(item["block_ids"]))
            if abs(e3_meta["beta"][index] - item["beta"][index]) > 1e-12
        }
    )
    e4_beta = item["beta"].copy()
    if edited_blocks:
        allowed = COMMON.by_block(item["pack"])
        point = e3_meta["point"]
        masked = validate_and_apply(
            item["beta"],
            item["block_ids"],
            item["protected"],
            [
                {"block_id": block, "scale": min(allowed.get(block, (1.0,))), "points": 1.0}
                for block in edited_blocks
            ],
            item["X"][item["train"]],
            budget_b=max(int(point.get("B") or 0), len(edited_blocks), 1),
            kappa=float(point.get("kappa") or 1.0),
            allowed_scales=allowed,
        )
        e4_beta = masked["beta"]
    scores["E4"] = _brier_on(
        y_eval,
        predict_with_intercept(item["X"][item["train"]], item["y"][item["train"]], item["X"][rows_eval], e4_beta),
    )
    keep = np.array([block not in set(edited_blocks) for block in item["block_ids"]])
    if edited_blocks and keep.any() and len(np.unique(item["y"][item["train"]])) > 1:
        beta_refit, intercept_refit = fit_logistic(item["X"][item["train"]][:, keep], item["y"][item["train"]], **item["fit_kwargs"])
        full = np.zeros_like(item["beta"])
        full[np.flatnonzero(keep)] = beta_refit
        scores["E5"] = _brier_on(y_eval, sigmoid(intercept_refit + item["X"][rows_eval] @ full))
    else:
        scores["E5"] = scores["identity"]
    no_brier, no_ece = cv_brier_ece(item["beta"], X_k, y_k, folds)
    candidates = []
    no_edit_brier, no_edit_ece = no_brier, no_ece
    candidates.append({"name": "no_edit", "brier": no_edit_brier, "ece": no_edit_ece, "n_edits": 0, "beta": item["beta"]})
    full_beta, accepted, rejected = apply_block_multipliers(
        item["beta"], item["block_ids"], edits, protected=item["protected"], ahpc=item["ahpc"], grade45=item["grade45"]
    )
    full_brier, full_ece = cv_brier_ece(full_beta, X_k, y_k, folds)
    candidates.append({"name": "full", "brier": full_brier, "ece": full_ece, "n_edits": len(accepted), "beta": full_beta})
    for edit in accepted:
        one_beta, one_accepted, _one_rejected = apply_block_multipliers(
            item["beta"], item["block_ids"], [edit], protected=item["protected"], ahpc=item["ahpc"], grade45=item["grade45"]
        )
        one_brier, one_ece = cv_brier_ece(one_beta, X_k, y_k, folds)
        candidates.append(
            {
                "name": f"block:{edit['block_id']}",
                "brier": one_brier,
                "ece": one_ece,
                "n_edits": len(one_accepted),
                "beta": one_beta,
            }
        )
    chosen_edit = choose_candidate(candidates)
    editor_p = predict_with_intercept(X_k, y_k, item["X"][rows_eval], chosen_edit["beta"])
    scores["editor"] = _brier_on(y_eval, editor_p)
    return {
        "scores": scores,
        "editor": {
            "decision": chosen_edit["name"],
            "cv_brier": chosen_edit["brier"],
            "cv_ece": chosen_edit["ece"],
            "n_proposed": len(edits),
            "n_accepted_in_full": len(accepted),
            "n_rejected": len(rejected),
            "rejected_reasons": sorted({row["reason"] for row in rejected}),
        },
        "n_eval": int(len(rows_eval)),
    }


def _summarize(plan: dict, records: list[dict]) -> dict:
    primary_k = int(plan["primary_k"])
    by_k = {}
    for k in plan["k"]:
        slice_rows = [row for row in records if row["k"] == int(k) and not row["descriptive"]]
        baselines = {}
        for name in list(BASELINES) + ["editor"]:
            per_seed = []
            for seed in range(1, int(plan["evaluation_seeds"]) + 1):
                values = [row["scores"][name] for row in slice_rows if row["seed"] == seed]
                per_seed.append(float(np.mean(values)))
            baselines[name] = bootstrap_intervals(per_seed)
        ranked = sorted((name for name in BASELINES), key=lambda name: (baselines[name]["mean"], name))
        strongest = ranked[0]
        deltas = []
        for seed in range(1, int(plan["evaluation_seeds"]) + 1):
            base = np.mean([row["scores"][strongest] for row in slice_rows if row["seed"] == seed])
            editor = np.mean([row["scores"]["editor"] for row in slice_rows if row["seed"] == seed])
            deltas.append(float(base - editor))
        delta = bootstrap_intervals(deltas)
        versus = {}
        for name in BASELINES:
            paired = []
            for seed in range(1, int(plan["evaluation_seeds"]) + 1):
                base = np.mean([row["scores"][name] for row in slice_rows if row["seed"] == seed])
                editor = np.mean([row["scores"]["editor"] for row in slice_rows if row["seed"] == seed])
                paired.append(float(base - editor))
            versus[name] = bootstrap_intervals(paired)
        by_k[str(k)] = {
            "mean_brier": baselines,
            "strongest_baseline": strongest,
            "delta_vs_strongest": delta,
            "delta_vs_each": versus,
            "clears_bar": clears_bar(delta, delta=float(plan["delta"])) if int(k) == primary_k else False,
            "tost_equivalent_vs_strongest": tost_equivalent(delta, delta=float(plan["delta"])),
        }
    primary = by_k[str(primary_k)]
    return {
        "label": "DEV-ONLY",
        "sealed_files_opened": False,
        "drug": "EMB",
        "primary_k": primary_k,
        "delta": float(plan["delta"]),
        "clears_bar": bool(primary["clears_bar"]),
        "primary": primary,
        "by_k": by_k,
        "stamps": now_stamps(),
        "plan_tag": "studyd-plan",
    }


def main() -> None:
    mode = sys.argv[1] if len(sys.argv) > 1 else "packs"
    plan = _require_plan()
    if mode not in {"packs", "score"}:
        raise SystemExit("Use packs or score.")
    cache_path = CACHE / "prepared.pkl"
    if mode == "score" and cache_path.is_file():
        with cache_path.open("rb") as handle:
            prepared = pickle.load(handle)
        print("loaded cache", len(prepared), flush=True)
    else:
        prepared = _prepare_targets(plan)
    if mode == "packs":
        _write_packs(plan, prepared)
        CACHE.mkdir(parents=True, exist_ok=True)
        with (CACHE / "prepared.pkl").open("wb") as handle:
            pickle.dump(prepared, handle)
        print("packs written", flush=True)
        return
    records = []
    provenance = []
    progress_path = CACHE / "score_rows.jsonl"
    done: set[tuple] = set()
    if progress_path.is_file():
        for line in progress_path.read_text(encoding="utf-8").splitlines():
            if not line.strip():
                continue
            row = json.loads(line)
            key = (row["fold"], row["lineage"], row["k"], row["seed"])
            done.add(key)
            records.append({key_name: row[key_name] for key_name in ("fold", "lineage", "descriptive", "k", "seed", "scores", "n_eval")})
            provenance.append({key_name: row[key_name] for key_name in ("fold", "lineage", "k", "seed", "editor", "n_eval")})
    progress_path.parent.mkdir(parents=True, exist_ok=True)
    with progress_path.open("a", encoding="utf-8") as progress:
        for item in prepared:
            _attach_grids(item)
            for k in plan["k"]:
                name = f"EMB_{item['fold']}_{item['lineage']}_k{k}"
                edits = _load_edits(name, int(plan["editor"]["max_edits"]))
                for seed in range(1, int(plan["evaluation_seeds"]) + 1):
                    key = (item["fold"], item["lineage"], int(k), seed)
                    if key in done:
                        continue
                    print("score", name, "seed", seed, flush=True)
                    outcome = _score_one(plan, item, int(k), seed, edits)
                    row = {
                        "fold": item["fold"],
                        "lineage": item["lineage"],
                        "descriptive": item["descriptive"],
                        "k": int(k),
                        "seed": seed,
                        "scores": outcome["scores"],
                        "n_eval": outcome["n_eval"],
                        "editor": outcome["editor"],
                    }
                    records.append({key_name: row[key_name] for key_name in ("fold", "lineage", "descriptive", "k", "seed", "scores", "n_eval")})
                    provenance.append({key_name: row[key_name] for key_name in ("fold", "lineage", "k", "seed", "editor", "n_eval")})
                    progress.write(json.dumps(row, sort_keys=True) + "\n")
                    progress.flush()
    summary = _summarize(plan, records)
    descriptive = [row for row in records if row["descriptive"]]
    summary["descriptive_mean_brier_k50"] = _descriptive_table(plan, descriptive)
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "studyd_results.json").write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    with (OUT / "provenance.jsonl").open("w", encoding="utf-8") as handle:
        for row in provenance:
            handle.write(json.dumps(row, sort_keys=True) + "\n")
    print("clears_bar", summary["clears_bar"], flush=True)


def _descriptive_table(plan: dict, records: list[dict]) -> dict:
    if not records:
        return {}
    k = int(plan["primary_k"])
    slice_rows = [row for row in records if row["k"] == k]
    out = {}
    for name in list(BASELINES) + ["editor"]:
        per_seed = []
        for seed in range(1, int(plan["evaluation_seeds"]) + 1):
            values = [row["scores"][name] for row in slice_rows if row["seed"] == seed]
            if values:
                per_seed.append(float(np.mean(values)))
        if per_seed:
            out[name] = bootstrap_intervals(per_seed)
    return out


if __name__ == "__main__":
    main()
