"""Stage 8 exploratory dev run. Reads no sealed file.

``verify`` measures the four review claims on the existing Study D run.
``packs`` writes the seed-0 target-informed packs and stops.
``select`` scores the selection fold. It stops before a winner if the editor
responses are missing.
``confirm`` scores the one selected arm on the confirmation fold.
"""

from __future__ import annotations

import json
import math
import os
import pickle
import subprocess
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
from core.timeutil import now_stamps  # noqa: E402
from data_build.mic import parse_mic_interval  # noqa: E402
from eval.metrics import brier  # noqa: E402
from eval.stage8 import (  # noqa: E402
    beta_strength,
    choose_brier,
    choose_logloss,
    ece_alone_veto,
    group12_predict,
    interval_probability,
    l2_sp_predict,
    log_loss_mean,
    saerens_em,
    score_probabilities,
    shifted_intercept_probability,
    shrunk_prevalence,
)
from eval.studyd import (  # noqa: E402
    apply_block_multipliers,
    bootstrap_intervals,
    cv_brier_ece,
    cv_folds,
    museamr_frozen_head,
    predict_with_intercept,
    sample_k,
)
from models.logistic import fit_logistic  # noqa: E402
from scripts.studyd_run import _editor_rows, _k_block_stats, _rng  # noqa: E402

OUT = ROOT / "outputs" / "stage8"
CACHE = Path("/tmp/stage8_cache")
STUDY_CACHE = Path("/tmp/studyd_cache")
SCORE_ROWS = STUDY_CACHE / "score_rows.jsonl"


def _plan() -> dict:
    tags = subprocess.check_output(["git", "tag", "--list", "stage8-plan"], cwd=ROOT, text=True).strip()
    if tags != "stage8-plan":
        raise SystemExit("Refusing: tag stage8-plan is missing. No Stage 8 fit is started.")
    return yaml.safe_load((ROOT / "config" / "stage8.yaml").read_text(encoding="utf-8"))


def _load_prepared() -> list[dict]:
    path = STUDY_CACHE / "prepared.pkl"
    if not path.is_file():
        raise SystemExit("Refusing: the Study D coefficient cache is missing.")
    with path.open("rb") as handle:
        return pickle.load(handle)


def _items(prepared: list[dict], fold: str) -> list[dict]:
    return [item for item in prepared if item["fold"] == fold]


def _metrics_from_rows(rows: list[dict], key: str) -> dict:
    seeds = sorted({row["seed"] for row in rows})
    per_seed = []
    per_seed_targets = []
    for seed in seeds:
        slice_rows = [row for row in rows if row["seed"] == seed]
        per_seed.append(float(np.mean([row[key] for row in slice_rows])))
        per_seed_targets.append([float(row[key]) for row in slice_rows])
    summary = bootstrap_intervals(per_seed)
    rng = np.random.default_rng(20261110)
    draws = []
    for _ in range(2000):
        chosen_seeds = rng.integers(0, len(per_seed_targets), size=len(per_seed_targets))
        values = []
        for index in chosen_seeds:
            target_values = per_seed_targets[int(index)]
            picked = rng.integers(0, len(target_values), size=len(target_values))
            values.append(float(np.mean([target_values[int(item)] for item in picked])))
        draws.append(float(np.mean(values)))
    summary["ci95_seeds_and_targets"] = [float(np.quantile(draws, 0.025)), float(np.quantile(draws, 0.975))]
    return summary


def _candidate_rows(item: dict, edits: list[dict], X_k, y_k, folds) -> tuple[list[dict], list[dict], list[dict]]:
    no_brier, no_ece = cv_brier_ece(item["beta"], X_k, y_k, folds)
    no_loss = _cv_logloss(item["beta"], X_k, y_k, folds)
    rows = [{"name": "no_edit", "brier": no_brier, "ece": no_ece, "logloss": no_loss, "n_edits": 0, "beta": item["beta"]}]
    full_beta, accepted, rejected = apply_block_multipliers(
        item["beta"], item["block_ids"], edits, protected=item["protected"], ahpc=item["ahpc"], grade45=item["grade45"]
    )
    full_brier, full_ece = cv_brier_ece(full_beta, X_k, y_k, folds)
    rows.append(
        {
            "name": "full",
            "brier": full_brier,
            "ece": full_ece,
            "logloss": _cv_logloss(full_beta, X_k, y_k, folds),
            "n_edits": len(accepted),
            "beta": full_beta,
        }
    )
    for edit in accepted:
        one_beta, one_accepted, _rejected = apply_block_multipliers(
            item["beta"], item["block_ids"], [edit], protected=item["protected"], ahpc=item["ahpc"], grade45=item["grade45"]
        )
        one_brier, one_ece = cv_brier_ece(one_beta, X_k, y_k, folds)
        rows.append(
            {
                "name": f"block:{edit['block_id']}",
                "brier": one_brier,
                "ece": one_ece,
                "logloss": _cv_logloss(one_beta, X_k, y_k, folds),
                "n_edits": len(one_accepted),
                "beta": one_beta,
            }
        )
    return rows, accepted, rejected


def _cv_logloss(beta, X_k, y_k, folds) -> float:
    losses = []
    for train, test in folds:
        probability = predict_with_intercept(X_k[train], y_k[train], X_k[test], beta)
        losses.append(log_loss_mean(y_k[test], probability))
    return float(np.mean(losses))


def _draw(item: dict, k: int, seed: int):
    y_val = item["y"][item["val"]]
    chosen = sample_k(y_val, k, _rng(item["fold"], item["lineage"], k, seed))
    rows_k = item["val"][chosen]
    mask = np.ones(len(item["val"]), dtype=bool)
    mask[chosen] = False
    return rows_k, item["val"][mask]


def _study_d_table(plan: dict) -> dict:
    if not SCORE_ROWS.is_file():
        return {"status": "score_rows_missing"}
    rows = [json.loads(line) for line in SCORE_ROWS.read_text(encoding="utf-8").splitlines() if line.strip()]
    official = json.loads((ROOT / "outputs" / "stage7" / "studyd_results.json").read_text(encoding="utf-8"))
    k = int(plan["k"])
    confirmatory = [row for row in rows if row["k"] == k and not row["descriptive"]]
    per_target = {}
    for fold, lineage in (("L3", "L2"), ("L3", "L4"), ("L4", "L2"), ("L4", "L3")):
        slice_rows = [row for row in confirmatory if row["fold"] == fold and row["lineage"] == lineage]
        per_target[f"{fold}/{lineage}"] = {}
        for name in ("identity", "museamr_frozen_head", "editor", "retrain_source_plus_k", "warm_start_k"):
            values = []
            for seed in range(1, 21):
                values.append(float(next(row["scores"][name] for row in slice_rows if row["seed"] == seed)))
            per_target[f"{fold}/{lineage}"][name] = bootstrap_intervals(values)
    dedup = {}
    four = {}
    for name in ("identity", "museamr_frozen_head", "editor"):
        dedup_values = []
        four_values = []
        for seed in range(1, 21):
            by_pair = {
                (row["fold"], row["lineage"]): float(row["scores"][name])
                for row in confirmatory
                if row["seed"] == seed
            }
            l2 = 0.5 * (by_pair[("L3", "L2")] + by_pair[("L4", "L2")])
            dedup_values.append(float(np.mean([l2, by_pair[("L3", "L4")], by_pair[("L4", "L3")]])))
            four_values.append(float(np.mean(list(by_pair.values()))))
        dedup[name] = bootstrap_intervals(dedup_values)
        four[name] = bootstrap_intervals(four_values)
    official_editor = official["by_k"]["50"]["mean_brier"]["editor"]["mean"]
    return {
        "k": k,
        "per_target": per_target,
        "four_target_mean": four,
        "lineage_deduplicated_mean": dedup,
        "matches_committed_editor_mean": abs(four["editor"]["mean"] - official_editor) < 1e-12,
        "committed_editor_mean": official_editor,
    }


def _id_overlap(prepared: list[dict]) -> dict:
    from core.paths import RAW
    from data_build.dedup import deduplicate
    from data_build.io_tables import read_table
    from data_build.labels import build_labels
    from features.catalogue import load_graded_list_named
    from features.who_map import load_genome, map_catalogue, token_grade_lookup
    from scripts.stage2_pilot import _mutations
    from scripts.stage6_screen import _genes_and_loci, _prepare_source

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
    labels, _counts = build_labels(phenotypes, plates, genomes, "EMB", float(screen["ecoff_mg_l"]["EMB"]))
    cohort, _dropped = deduplicate(labels, wgs)
    catalogue = load_graded_list_named(RAW / "who" / "web_annex_b.bin", {"Ethambutol": "EMB"})
    mapped = map_catalogue(catalogue, _mutations(genes, set(cohort["UNIQUEID"].astype(str))), loci, genome)
    grades, _conflicts = token_grade_lookup(mapped["rows"], catalogue)
    overlap = {}
    CACHE.mkdir(parents=True, exist_ok=True)
    for fold in ("L3", "L4"):
        print("context", fold, flush=True)
        shared = _prepare_source(cohort, grades, genes, loci, genome, study, gene_classes, fold)
        reference = next(item["y"] for item in prepared if item["fold"] == fold)
        if not np.array_equal(shared["y"], reference):
            raise RuntimeError(f"Rebuilt {fold} labels do not match the Study D cache.")
        ids = [str(item) for item in shared["built"]["sample_ids"]]
        source = shared["source"].drop_duplicates("UNIQUEID").set_index("UNIQUEID")
        mic_low = []
        mic_high = []
        sites = []
        for sample_id in ids:
            interval = parse_mic_interval(None if sample_id not in source.index else source.loc[sample_id, "MIC"])
            if interval is None:
                mic_low.append(np.nan)
                mic_high.append(np.nan)
            else:
                mic_low.append(interval[0])
                mic_high.append(interval[1])
            sites.append(str(source.loc[sample_id, "SITEID"]))
        mutations = _mutations(genes, set(ids))
        hetero = {gene: np.zeros(len(ids), dtype=float) for gene in genes}
        index = {sample_id: position for position, sample_id in enumerate(ids)}
        for record in mutations.itertuples(index=False):
            frs = float(record.FRS) if record.FRS == record.FRS else float("nan")
            if not (0.10 <= frs < 0.75):
                continue
            position = index.get(str(record.UNIQUEID))
            gene = str(record.GENE)
            if position is None or gene not in hetero:
                continue
            hetero[gene][position] += 1.0
        payload = {
            "ids": ids,
            "sites": sites,
            "lineage": [str(value) for value in shared["lineage"]],
            "mic_low": mic_low,
            "mic_high": mic_high,
            "hetero": hetero,
        }
        with (CACHE / f"{fold}.pkl").open("wb") as handle:
            pickle.dump(payload, handle)
        overlap[fold] = payload
    left = [overlap["L3"]["ids"][index] for index in next(item["val"] for item in prepared if item["fold"] == "L3" and item["lineage"] == "L2")]
    right = [overlap["L4"]["ids"][index] for index in next(item["val"] for item in prepared if item["fold"] == "L4" and item["lineage"] == "L2")]
    left_set = set(left)
    right_set = set(right)
    k_overlap = []
    y_left = next(item["y"][item["val"]] for item in prepared if item["fold"] == "L3" and item["lineage"] == "L2")
    y_right = next(item["y"][item["val"]] for item in prepared if item["fold"] == "L4" and item["lineage"] == "L2")
    for seed in range(1, 21):
        a = sample_k(y_left, 50, _rng("L3", "L2", 50, seed))
        b = sample_k(y_right, 50, _rng("L4", "L2", 50, seed))
        drawn_left = {left[index] for index in a}
        drawn_right = {right[index] for index in b}
        k_overlap.append(len(drawn_left & drawn_right))
    return {
        "l2_n_fold_L3": len(left_set),
        "l2_n_fold_L4": len(right_set),
        "l2_id_intersection": len(left_set & right_set),
        "l2_id_sets_equal": left_set == right_set,
        "k50_shared_id_counts": k_overlap,
        "k50_mean_shared_ids": float(np.mean(k_overlap)),
        "k50_draws_identical": all(count == 50 for count in k_overlap),
    }


def _ece_replay(plan: dict, prepared: list[dict]) -> dict:
    counts = {"draws": 0, "ece_alone_veto": 0, "any_brier_improvement": 0, "by_k": {}}
    for k in (10, 25, 50, 100):
        counts["by_k"][str(k)] = {"draws": 0, "ece_alone_veto": 0, "any_brier_improvement": 0}
    for item in prepared:
        if item["descriptive"]:
            continue
        for k in (10, 25, 50, 100):
            name = f"EMB_{item['fold']}_{item['lineage']}_k{k}"
            path = ROOT / "outputs" / "stage7" / "grok_responses" / f"{name}.json"
            edits = json.loads(path.read_text(encoding="utf-8")).get("edits", [])
            for seed in range(1, 21):
                rows_k, _rows_eval = _draw(item, k, seed)
                X_k = item["X"][rows_k]
                y_k = item["y"][rows_k]
                folds = cv_folds(y_k, cap=5, seed=20261111 + seed)
                if folds is None:
                    continue
                candidates, _accepted, _rejected = _candidate_rows(item, edits, X_k, y_k, folds)
                veto = ece_alone_veto(candidates)
                better = any(row["name"] != "no_edit" and row["brier"] < candidates[0]["brier"] - 1e-15 for row in candidates)
                counts["draws"] += 1
                counts["by_k"][str(k)]["draws"] += 1
                counts["any_brier_improvement"] += int(better)
                counts["by_k"][str(k)]["any_brier_improvement"] += int(better)
                counts["ece_alone_veto"] += int(veto)
                counts["by_k"][str(k)]["ece_alone_veto"] += int(veto)
                if k <= 50:
                    counts["k_at_most_50_draws"] = counts.get("k_at_most_50_draws", 0) + 1
                    counts["k_at_most_50_ece_alone_veto"] = counts.get("k_at_most_50_ece_alone_veto", 0) + int(veto)
    return counts


def _augment(item: dict, context: dict | None) -> tuple[np.ndarray, np.ndarray]:
    features = item["features"]
    X = item["X"]
    genes = features["gene"].astype(str).to_numpy()
    consequences = features["consequence"].astype(str).to_numpy()
    protected = features["protected"].to_numpy(dtype=bool)
    columns = [X]
    emb = genes == "embB"
    ubi = np.isin(genes, ["ubiA", "Rv3806c"])
    promoter = (genes == "embA") & (consequences == "promoter")
    emb_any = X[:, emb].max(axis=1) if emb.any() else np.zeros(len(X))
    ubi_any = X[:, ubi].max(axis=1) if ubi.any() else np.zeros(len(X))
    prom_any = X[:, promoter].max(axis=1) if promoter.any() else np.zeros(len(X))
    columns.append(np.column_stack([emb_any * ubi_any, emb_any * prom_any]))
    for gene in sorted(set(genes)):
        mask = (genes == gene) & ~protected
        burden = X[:, mask].sum(axis=1) if mask.any() else np.zeros(len(X))
        columns.append(burden.reshape(-1, 1))
    if context is not None:
        for gene, values in sorted(context["hetero"].items()):
            columns.append(np.asarray(values, dtype=float).reshape(-1, 1))
    return np.column_stack(columns), item["beta"]


def _log2_bounds(values: list[float]) -> np.ndarray:
    out = []
    for value in values:
        if value is None or (isinstance(value, float) and not math.isfinite(value)):
            out.append(value)
            continue
        if value <= 0:
            out.append(-math.inf)
        else:
            out.append(math.log2(float(value)))
    return np.asarray(out, dtype=float)


def _score_new(item: dict, context: dict | None, k: int, seed: int, edits: list[dict] | None) -> dict:
    rows_k, rows_eval = _draw(item, k, seed)
    X_k = item["X"][rows_k]
    y_k = item["y"][rows_k]
    y_eval = item["y"][rows_eval]
    X_eval = item["X"][rows_eval]
    folds = cv_folds(y_k, cap=5, seed=20261111 + seed)
    source_p_k = predict_with_intercept(item["X"][item["train"]], item["y"][item["train"]], X_k, item["beta"])
    source_p_eval = predict_with_intercept(item["X"][item["train"]], item["y"][item["train"]], X_eval, item["beta"])
    pi_source = float(item["y"][item["train"]].mean())
    wanted = item.get("only")
    out = {}

    def keep(name: str) -> bool:
        return wanted is None or name in wanted

    if keep("saerens_em"):
        out["saerens_em"] = score_probabilities(y_eval, saerens_em(source_p_k, source_p_eval, pi_source))
    strength, status = beta_strength(item.get("source_prevalences") or [pi_source])
    pi_target = shrunk_prevalence(int(y_k.sum()), len(y_k), pi_source, strength)
    if keep("eb_shrunk_intercept"):
        out["eb_shrunk_intercept"] = score_probabilities(
            y_eval,
            shifted_intercept_probability(
                item["X"][item["train"]], item["y"][item["train"]], X_eval, item["beta"], pi_source, pi_target
            ),
        )
    out["eb_status"] = status
    out["eb_strength"] = strength
    if folds is not None and (keep("l2_sp") or keep("group12_gamma") or keep("gate_brier") or keep("gate_logloss")):
        if keep("l2_sp"):
            probability, lam = l2_sp_predict(X_k, y_k, X_eval, item["beta"], folds)
            scored = score_probabilities(y_eval, probability)
            scored["lambda"] = lam
            out["l2_sp"] = scored
        if keep("group12_gamma"):
            grades = item["features"]["grade_after_rules"].astype(str).tolist()
            gamma_p, gamma = group12_predict(X_k, y_k, X_eval, item["beta"], grades, folds)
            deviation = score_probabilities(y_eval, gamma_p)
            deviation["gamma"] = gamma
            deviation["deviation"] = "group12_protection_rule"
            out["group12_gamma"] = deviation
        if edits is not None and (keep("gate_brier") or keep("gate_logloss")):
            candidates, _accepted, _rejected = _candidate_rows(item, edits, X_k, y_k, folds)
            for key, chooser in (("gate_brier", choose_brier), ("gate_logloss", choose_logloss)):
                if not keep(key):
                    continue
                chosen = chooser(candidates)
                probability = predict_with_intercept(X_k, y_k, X_eval, chosen["beta"])
                scored = score_probabilities(y_eval, probability)
                scored["decision"] = chosen["name"]
                out[key] = scored
    if context is not None and (keep("features_frozen_head") or keep("features_identity") or keep("interval_mic") or keep("lgbm_source_plus_k")):
        from postprocess.intercept import sigmoid

        if keep("features_frozen_head") or keep("features_identity"):
            augmented = item.get("augmented")
            beta_aug = item.get("beta_aug")
            intercept_aug = item.get("intercept_aug")
            if augmented is None:
                augmented, _old = _augment(item, context)
                beta_aug, intercept_aug = fit_logistic(augmented[item["train"]], item["y"][item["train"]], **item["fit_kwargs"])
                item["augmented"] = augmented
                item["beta_aug"] = beta_aug
                item["intercept_aug"] = intercept_aug
            if keep("features_frozen_head"):
                head = predict_with_intercept(augmented[rows_k], y_k, augmented[rows_eval], beta_aug)
                out["features_frozen_head"] = score_probabilities(y_eval, head)
            if keep("features_identity"):
                out["features_identity"] = score_probabilities(y_eval, sigmoid(intercept_aug + augmented[rows_eval] @ beta_aug))
        if keep("interval_mic"):
            low = _log2_bounds(context["mic_low"])
            high = _log2_bounds(context["mic_high"])
            cached = item.get("interval_probability")
            if cached is None:
                try:
                    cached = interval_probability(item["X"][item["train"]], low[item["train"]], high[item["train"]], item["X"])
                except Exception as exc:
                    cached = exc
                item["interval_probability"] = cached
            if isinstance(cached, Exception):
                out["interval_mic"] = {"status": "failed", "error": type(cached).__name__}
            else:
                out["interval_mic"] = score_probabilities(y_eval, cached[rows_eval])
        if keep("lgbm_source_plus_k"):
            try:
                import lightgbm as lgb

                both = np.concatenate([item["train"], rows_k])
                model = lgb.LGBMClassifier(
                    n_estimators=100,
                    learning_rate=0.05,
                    num_leaves=15,
                    min_child_samples=20,
                    subsample=0.8,
                    colsample_bytree=0.8,
                    random_state=20261110,
                    verbosity=-1,
                    n_jobs=1,
                )
                model.fit(item["X"][both], item["y"][both])
                out["lgbm_source_plus_k"] = score_probabilities(y_eval, model.predict_proba(X_eval)[:, 1])
                out["lgbm_version"] = lgb.__version__
            except Exception as exc:
                out["lgbm_source_plus_k"] = {"status": "failed", "error": type(exc).__name__}
    return out


def _source_prevalences(prepared: list[dict], fold: str) -> list[float]:
    """Prevalence of each source lineage, from the target-split train labels."""
    values = []
    for item in _items(prepared, fold):
        if item["lineage"] == fold:
            continue
        # Train excludes the target lineage and the outer held-out lineage.
        values.append(float(item["y"][item["train"]].mean()))
    return values


def _write_editor_packs(plan: dict, prepared: list[dict], fold: str) -> None:
    prompt_dir = OUT / "prompts"
    prompt_dir.mkdir(parents=True, exist_ok=True)
    system = (ROOT / "config" / "prompts" / "stage8_system.txt").read_text(encoding="utf-8")
    manifest = []
    k = int(plan["k"])
    for item in _items(prepared, fold):
        y_val = item["y"][item["val"]]
        chosen = sample_k(y_val, k, _rng(item["fold"], item["lineage"], k, 0))
        rows_k = item["val"][chosen]
        y_k = item["y"][rows_k]
        folds = cv_folds(y_k, cap=5, seed=20261111)
        train_local = folds[0][0]
        rows_train = rows_k[train_local]
        stats = _k_block_stats(item["X"][rows_train], item["y"][rows_train], item["block_ids"])
        source_p = predict_with_intercept(item["X"][item["train"]], item["y"][item["train"]], item["X"][rows_train], item["beta"])
        residual = item["y"][rows_train] - source_p
        by_block = {}
        for block in set(item["block_ids"]):
            columns = [index for index, name in enumerate(item["block_ids"]) if name == block]
            carriers = np.any(item["X"][rows_train][:, columns] > 0, axis=1)
            by_block[block] = None if not np.any(carriers) else float(np.mean(residual[carriers]))
        rows = []
        for row in _editor_rows(item["pack"], stats, int(plan["editor"]["max_blocks_in_pack"])):
            row = dict(row)
            row["train_mean_residual"] = by_block.get(row["block_id"])
            row["source_beta_sum"] = row["beta_sum"]
            rows.append(row)
        rows.sort(key=lambda record: (-abs(record["train_mean_residual"] or 0.0), record["block_id"]))
        payload = {
            "drug": "EMB",
            "fold": item["fold"],
            "target": item["lineage"],
            "k": k,
            "label": "EXPLORATORY",
            "system": system.strip(),
            "blocks": rows[: int(plan["editor"]["max_blocks_in_pack"])],
        }
        name = f"EMB_{item['fold']}_{item['lineage']}_k{k}"
        path = prompt_dir / f"{name}.json"
        path.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        manifest.append({"id": name, "sha256": sha256_json(payload)})
        print("pack", name, flush=True)
    (prompt_dir / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")


def _editor_edits(name: str, limit: int) -> list[dict] | None:
    path = OUT / "grok_responses" / f"{name}.json"
    if not path.is_file():
        return None
    edits = json.loads(path.read_text(encoding="utf-8")).get("edits", [])
    if len(edits) > limit:
        raise SystemExit(f"Refusing: {name} has more than {limit} edits.")
    return edits


def _selection_records(plan: dict, prepared: list[dict]) -> list[dict]:
    fold = plan["selection"]["fold"]
    context = None
    context_path = CACHE / f"{fold}.pkl"
    if context_path.is_file():
        with context_path.open("rb") as handle:
            context = pickle.load(handle)
    records = []
    k = int(plan["k"])
    for item in _items(prepared, fold):
        item = dict(item)
        if context is not None and "lineage" in context:
            codes = np.asarray(context["lineage"])
            train = item["train"]
            item["source_prevalences"] = [
                float(item["y"][train][codes[train] == code].mean()) for code in sorted(set(codes[train]))
            ]
        else:
            item["source_prevalences"] = [float(other["y"][other["train"]].mean()) for other in _items(prepared, fold)]
        name = f"EMB_{item['fold']}_{item['lineage']}_k{k}"
        edits = _editor_edits(name, int(plan["editor"]["max_edits"]))
        legacy = json.loads((ROOT / "outputs" / "stage7" / "grok_responses" / f"{name}.json").read_text(encoding="utf-8")).get("edits", [])
        for seed in range(1, int(plan["seeds"]) + 1):
            print("select", name, seed, flush=True)
            scored = _score_new(item, context, k, seed, legacy)
            if edits is not None:
                rows_k, rows_eval = _draw(item, k, seed)
                folds = cv_folds(item["y"][rows_k], cap=5, seed=20261111 + seed)
                candidates, _accepted, _rejected = _candidate_rows(item, edits, item["X"][rows_k], item["y"][rows_k], folds)
                from eval.studyd import choose_candidate

                chosen = choose_candidate(candidates)
                probability = predict_with_intercept(item["X"][rows_k], item["y"][rows_k], item["X"][rows_eval], chosen["beta"])
                target_score = score_probabilities(item["y"][rows_eval], probability)
                target_score["decision"] = chosen["name"]
                scored["target_editor"] = target_score
            records.append({"fold": fold, "lineage": item["lineage"], "seed": seed, "scores": scored})
    return records


def _arm_table(records: list[dict], lineages: list[str], arms: list[str]) -> dict:
    table = {}
    for arm in arms:
        per_seed = []
        present = True
        for seed in range(1, 21):
            values = []
            for lineage in lineages:
                row = next(item for item in records if item["seed"] == seed and item["lineage"] == lineage)
                if arm not in row["scores"] or "brier" not in row["scores"][arm]:
                    present = False
                    break
                values.append(float(row["scores"][arm]["brier"]))
            if not present:
                break
            per_seed.append(float(np.mean(values)))
        if present and per_seed:
            summary = bootstrap_intervals(per_seed)
            per_seed_targets = []
            for seed in range(1, 21):
                per_seed_targets.append(
                    [
                        float(
                            next(item for item in records if item["seed"] == seed and item["lineage"] == lineage)["scores"][arm]["brier"]
                        )
                        for lineage in lineages
                    ]
                )
            rng = np.random.default_rng(20261110)
            draws = []
            for _ in range(2000):
                chosen = rng.integers(0, len(per_seed_targets), size=len(per_seed_targets))
                values = []
                for index in chosen:
                    target_values = per_seed_targets[int(index)]
                    picked = rng.integers(0, len(target_values), size=len(target_values))
                    values.append(float(np.mean([target_values[int(item)] for item in picked])))
                draws.append(float(np.mean(values)))
            summary["ci95_seeds_and_targets"] = [float(np.quantile(draws, 0.025)), float(np.quantile(draws, 0.975))]
            extras = {}
            for metric in ("reliability", "resolution", "uncertainty", "auroc", "auprc"):
                metric_seeds = []
                for seed in range(1, 21):
                    metric_values = []
                    for lineage in lineages:
                        row = next(item for item in records if item["seed"] == seed and item["lineage"] == lineage)
                        value = row["scores"][arm].get(metric)
                        if value is None:
                            metric_values = []
                            break
                        metric_values.append(float(value))
                    if metric_values:
                        metric_seeds.append(float(np.mean(metric_values)))
                if len(metric_seeds) == 20:
                    extras[metric] = bootstrap_intervals(metric_seeds)
            summary["components"] = extras
            table[arm] = summary
    return table


def _site_check(prepared: list[dict], fold: str) -> dict:
    path = CACHE / f"{fold}.pkl"
    if not path.is_file():
        return {"status": "context_missing"}
    with path.open("rb") as handle:
        context = pickle.load(handle)
    sites = np.asarray(context["sites"])
    report = {}
    for item in _items(prepared, fold):
        if item["lineage"] not in {"L2", "L4", "L1"}:
            continue
        val = item["val"]
        y = item["y"]
        held_rows = []
        for site in sorted(set(sites[val].tolist())):
            mask = sites[val] == site
            n = int(mask.sum())
            resistant = int(y[val][mask].sum())
            if n < 30 or resistant < 5:
                continue
            held = val[mask]
            others = val[~mask]
            if len(np.unique(y[others])) < 2:
                continue
            identity = predict_with_intercept(item["X"][item["train"]], y[item["train"]], item["X"][held], item["beta"])
            shifted = predict_with_intercept(item["X"][others], y[others], item["X"][held], item["beta"])
            held_rows.append(
                {
                    "n": n,
                    "n_resistant": resistant,
                    "identity_brier": float(brier(y[held], identity)),
                    "other_sites_intercept_brier": float(brier(y[held], shifted)),
                }
            )
        held_rows.sort(key=lambda row: (-row["n"], -row["n_resistant"]))
        report[item["lineage"]] = {"n_sites": len(held_rows), "sites": held_rows}
    return report


def main() -> None:
    mode = sys.argv[1] if len(sys.argv) > 1 else "verify"
    plan = _plan()
    prepared = _load_prepared()
    OUT.mkdir(parents=True, exist_ok=True)
    if mode == "verify":
        print("verify table", flush=True)
        table = _study_d_table(plan)
        print("verify ids", flush=True)
        overlap = _id_overlap(prepared)
        sites = _site_check(prepared, plan["selection"]["fold"])
        print("verify ece", flush=True)
        veto = _ece_replay(plan, prepared)
        payload = {
            "label": "EXPLORATORY",
            "sealed_files_opened": False,
            "stamps": now_stamps(),
            "duplicate_targets": overlap,
            "site_loso": sites,
            "per_target_and_deduplicated": table,
            "ece_veto": veto,
            "frozen_head": "eval.studyd.museamr_frozen_head refits the intercept on the k rows only.",
            "warm_start": "scripts.studyd_run continues saga for 200 iterations on the k rows with no penalty toward the source coefficients.",
        }
        (OUT / "verification.json").write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        print("verify written", flush=True)
        return
    if mode == "packs":
        _write_editor_packs(plan, prepared, plan["selection"]["fold"])
        return
    if mode == "select":
        if not (CACHE / "L3.pkl").is_file():
            raise SystemExit("Refusing: run verify before select so the source context exists.")
        responses = list((OUT / "grok_responses").glob("EMB_L3_*.json")) if (OUT / "grok_responses").exists() else []
        if len(responses) < 3:
            _write_editor_packs(plan, prepared, plan["selection"]["fold"])
            print("packs written; editor responses missing", flush=True)
            return
        records = _selection_records(plan, prepared)
        arms = list(plan["eligible_for_selection"]) + ["group12_gamma", "features_identity"]
        table = _arm_table(records, plan["selection"]["confirmatory_targets"], arms)
        ranked = sorted((name for name in plan["eligible_for_selection"] if name in table), key=lambda name: (table[name]["mean"], name))
        winner = ranked[0] if ranked else None
        payload = {
            "label": "EXPLORATORY",
            "sealed_files_opened": False,
            "stamps": now_stamps(),
            "table": table,
            "winner": winner,
            "winner_eligible": True,
        }
        (OUT / "selection.json").write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        with (CACHE / "selection_records.pkl").open("wb") as handle:
            pickle.dump(records, handle)
        print("winner", winner, flush=True)
        return
    if mode == "confirm":
        selection = json.loads((OUT / "selection.json").read_text(encoding="utf-8"))
        winner = selection["winner"]
        if winner is None or winner in plan["not_eligible_for_selection"]:
            raise SystemExit("Refusing: there is no eligible confirmation arm.")
        fold = plan["confirmation"]["fold"]
        if winner == "target_editor" and not list((OUT / "grok_responses").glob("EMB_L4_*.json")):
            _write_editor_packs(plan, prepared, fold)
            print("confirmation packs written; editor responses missing", flush=True)
            return
        context = None
        if (CACHE / f"{fold}.pkl").is_file():
            with (CACHE / f"{fold}.pkl").open("rb") as handle:
                context = pickle.load(handle)
        records = []
        k = int(plan["k"])
        for item in _items(prepared, fold):
            if item["lineage"] not in plan["confirmation"]["confirmatory_targets"]:
                continue
            item = dict(item)
            item["only"] = {winner}
            if context is not None and "lineage" in context:
                codes = np.asarray(context["lineage"])
                train = item["train"]
                item["source_prevalences"] = [
                    float(item["y"][train][codes[train] == code].mean()) for code in sorted(set(codes[train]))
                ]
            edits = None
            if winner in {"gate_brier", "gate_logloss"}:
                edits = json.loads(
                    (ROOT / "outputs" / "stage7" / "grok_responses" / f"EMB_{fold}_{item['lineage']}_k{k}.json").read_text(encoding="utf-8")
                ).get("edits", [])
            if winner == "target_editor":
                edits = _editor_edits(f"EMB_{fold}_{item['lineage']}_k{k}", int(plan["editor"]["max_edits"]))
                if edits is None:
                    raise SystemExit("Refusing: a confirmation editor response is missing.")
            for seed in range(1, int(plan["seeds"]) + 1):
                print("confirm", item["lineage"], seed, flush=True)
                scored = _score_new(item, context, k, seed, edits)
                if winner == "target_editor":
                    rows_k, rows_eval = _draw(item, k, seed)
                    folds = cv_folds(item["y"][rows_k], cap=5, seed=20261111 + seed)
                    candidates, _a, _r = _candidate_rows(item, edits, item["X"][rows_k], item["y"][rows_k], folds)
                    from eval.studyd import choose_candidate

                    chosen = choose_candidate(candidates)
                    probability = predict_with_intercept(item["X"][rows_k], item["y"][rows_k], item["X"][rows_eval], chosen["beta"])
                    scored["target_editor"] = score_probabilities(item["y"][rows_eval], probability)
                records.append({"lineage": item["lineage"], "seed": seed, "scores": scored})
        table = _arm_table(records, plan["confirmation"]["confirmatory_targets"], [winner])
        study_rows = [json.loads(line) for line in SCORE_ROWS.read_text(encoding="utf-8").splitlines() if line.strip()]
        baselines = {}
        for name in plan["equal_information_baselines"]:
            if name in {"saerens_em", "eb_shrunk_intercept", "l2_sp"}:
                continue
            values = []
            for seed in range(1, 21):
                pair = []
                for lineage in plan["confirmation"]["confirmatory_targets"]:
                    row = next(
                        item
                        for item in study_rows
                        if item["fold"] == fold and item["lineage"] == lineage and item["k"] == k and item["seed"] == seed
                    )
                    pair.append(float(row["scores"][name]))
                values.append(float(np.mean(pair)))
            baselines[name] = bootstrap_intervals(values)
        strongest = sorted(baselines, key=lambda name: (baselines[name]["mean"], name))[0]
        delta_values = []
        winner_seeds = []
        for seed in range(1, 21):
            winner_seeds.append(
                float(
                    np.mean(
                        [
                            next(item for item in records if item["seed"] == seed and item["lineage"] == lineage)["scores"][winner]["brier"]
                            for lineage in plan["confirmation"]["confirmatory_targets"]
                        ]
                    )
                )
            )
        for seed in range(1, 21):
            pair = []
            for lineage in plan["confirmation"]["confirmatory_targets"]:
                row = next(
                    item
                    for item in study_rows
                    if item["fold"] == fold and item["lineage"] == lineage and item["k"] == k and item["seed"] == seed
                )
                pair.append(float(row["scores"][strongest]))
            delta_values.append(float(np.mean(pair)) - winner_seeds[seed - 1])
        delta = bootstrap_intervals(delta_values)
        per_target_delta = []
        for seed in range(1, 21):
            pair = []
            for lineage in plan["confirmation"]["confirmatory_targets"]:
                base = next(
                    item
                    for item in study_rows
                    if item["fold"] == fold and item["lineage"] == lineage and item["k"] == k and item["seed"] == seed
                )
                win = next(item for item in records if item["seed"] == seed and item["lineage"] == lineage)
                pair.append(float(base["scores"][strongest]) - float(win["scores"][winner]["brier"]))
            per_target_delta.append(pair)
        rng = np.random.default_rng(20261110)
        draws = []
        for _ in range(2000):
            chosen = rng.integers(0, len(per_target_delta), size=len(per_target_delta))
            values = []
            for index in chosen:
                target_values = per_target_delta[int(index)]
                picked = rng.integers(0, len(target_values), size=len(target_values))
                values.append(float(np.mean([target_values[int(item)] for item in picked])))
            draws.append(float(np.mean(values)))
        delta["ci95_seeds_and_targets"] = [float(np.quantile(draws, 0.025)), float(np.quantile(draws, 0.975))]
        payload = {
            "label": "EXPLORATORY",
            "sealed_files_opened": False,
            "stamps": now_stamps(),
            "winner": winner,
            "table": table,
            "study_d_baselines": baselines,
            "strongest_study_d_baseline": strongest,
            "delta_vs_strongest": delta,
            "beats_delta": bool(delta["mean"] >= float(plan["delta"])),
        }
        (OUT / "confirmation.json").write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        print("beats_delta", payload["beats_delta"], strongest, flush=True)
        return
    raise SystemExit("Use verify, packs, select, or confirm.")


if __name__ == "__main__":
    main()
