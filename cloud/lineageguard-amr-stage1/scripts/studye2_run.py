"""Study E2 dev runner. Refuses to fit unless the tag studyE2-plan exists.

Evaluation draws do not choose omega, rho, lambda, or the triage thresholds.
No sealed path is read.
"""

from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "1")

import numpy as np
import yaml
from numpy.random import SeedSequence, default_rng

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from core.paths import RAW, assert_development_path  # noqa: E402
from core.timeutil import now_stamps  # noqa: E402
from data_build.io_tables import read_table  # noqa: E402
from eval.metrics import brier  # noqa: E402
from eval.studyd import bootstrap_intervals, cv_folds, predict_with_intercept  # noqa: E402
from eval.studye import (  # noqa: E402
    _probabilities,
    category_table,
    cdf_at_cuts,
    choose_lambda,
    essential_agreement,
    fit_l2sp,
    fit_source_ordinal,
    gaussian_interval_model,
    indicator_and_mask,
    mean_rps,
    median_category,
    ranked_probability_rows,
)
from eval.studye2 import (  # noqa: E402
    LAMBDAS,
    ablation_share,
    adjacent_cut_indices,
    choose_binary_lambda,
    clsi_rates,
    fit_binary_l2sp,
    fit_calibration_slope,
    fit_ecoff_weighted_source,
    fit_free_thresholds,
    fit_l2sp_weighted,
    fit_location_scale,
    fit_pooled,
    fit_ppo,
    leave_one_site_range,
    mondrian_thresholds,
    per_cut_brier,
    ppo_probabilities,
    predict_location_scale,
    triage_from_probability,
    wild_cluster_statistic,
)
from features.catalogue import load_graded_list_named  # noqa: E402
from features.matrix import build_matrix  # noqa: E402
from features.who_map import load_genome, map_catalogue, token_grade_lookup  # noqa: E402
from models.logistic import fit_logistic  # noqa: E402
from scripts.studye_run import (  # noqa: E402
    _draw,
    _genes,
    _log_bounds,
    _side,
    _spans,
    _wells,
    build_cohort,
)

OUT = ROOT / "outputs" / "stage10"
OMEGAS = (1.0, 2.0, 5.0, 10.0, 20.0)
RHOS = (0.0, 0.25, 0.5, 0.75, 1.0)
BASELINES = ("A1", "A2", "A3", "pooled", "k_only")
CANDIDATES = ("A4", "ppo", "ecoff_weighted")
ARMS = ("A0",) + BASELINES + CANDIDATES + ("binary_frozen_head", "binary_l2sp")


def _require_plan_tag() -> None:
    try:
        subprocess.check_output(["git", "rev-parse", "studyE2-plan"], cwd=ROOT, stderr=subprocess.DEVNULL)
    except subprocess.CalledProcessError as exc:
        raise SystemExit("Refusing: tag studyE2-plan is missing.") from exc


def _matrix(context: dict, cohort, carrier_rows: np.ndarray) -> tuple[np.ndarray, object]:
    built = build_matrix(
        context["mutations"],
        cohort,
        drug=context["drug"],
        grades=context["grades"],
        gene_classes=context["gene_classes"],
        af_threshold=context["af"],
        min_carriers=context["min_carriers"],
        linkage_r=context["linkage_r"],
        genes=context["genes"],
        loci=context["loci"],
        genome=context["genome"],
        carrier_rows=carrier_rows,
    )
    mask = built["X"][carrier_rows].sum(axis=0) >= context["min_carriers"]
    if not np.any(mask):
        mask = np.ones(built["X"].shape[1], dtype=bool)
    plate = (cohort["PLATEDESIGN"].astype(str) == "UKMYC6").to_numpy(dtype=float)
    X = np.column_stack([built["X"][:, mask], plate])
    features = built["features"].iloc[np.flatnonzero(mask)].reset_index(drop=True)
    return X, features


def _context(drug: str, cohort) -> dict:
    study = yaml.safe_load((ROOT / "config" / "study.yaml").read_text(encoding="utf-8"))
    classes = yaml.safe_load((ROOT / "config" / "gene_classes.yaml").read_text(encoding="utf-8"))
    inventory = json.loads((ROOT / "outputs" / "stage6" / "inventory.json").read_text(encoding="utf-8"))
    entry = inventory["drugs"][drug]
    genes, loci = _genes(entry)
    from scripts.stage2_pilot import _mutations

    genome = load_genome(assert_development_path(RAW / "cryptic" / "NC_000962.3.fasta"))
    catalogue = load_graded_list_named(
        assert_development_path(RAW / "who" / "web_annex_b.bin"),
        {entry["who_name"]: drug},
    )
    mutations = _mutations(genes, set(cohort["UNIQUEID"].astype(str)))
    mapped = map_catalogue(catalogue, mutations, loci, genome)
    grades, _conflicts = token_grade_lookup(mapped["rows"], catalogue)
    return {
        "drug": drug,
        "mutations": mutations,
        "grades": grades,
        "gene_classes": {name: spec["gene_class"] for name, spec in classes["classes"].items()},
        "genes": genes,
        "loci": loci,
        "genome": genome,
        "af": float(study["features"]["allele_frequency_primary"]),
        "min_carriers": int(study["features"]["min_carriers"]),
        "linkage_r": float(study["features"]["linkage_abs_r"]),
    }


def _pack_metrics(item: dict, rows: np.ndarray, probs: np.ndarray) -> dict:
    cdf = cdf_at_cuts(probs, item["cuts"])
    low = item["low"][rows]
    high = item["high"][rows]
    scores = ranked_probability_rows(cdf, low, high, item["cuts"])
    keep = item["comparable"][rows]
    probability = 1.0 - cdf[:, item["ecoff_index"]]
    y = item["ecoff_y"][rows]
    calls = triage_from_probability(probability[keep], item["t_s"], item["t_r"])
    rates = clsi_rates(calls, y[keep].astype(int))
    se = (probability[keep] - y[keep].astype(float)) ** 2
    return {
        "rps": float(np.nanmean(scores)),
        "ea": essential_agreement(median_category(probs), [item["spans"][int(i)] for i in rows]),
        "brier": float(brier(y[keep].astype(int), probability[keep])) if np.any(keep) else None,
        "very_major_error": rates["very_major_error"],
        "major_error": rates["major_error"],
        "abstention": rates["abstention"],
        "n_dropped_no_call": int((~keep).sum()),
        "per_cut": per_cut_brier(cdf, low, high, item["cuts"]),
        "sites_rps": _site_map(item, rows, scores),
        "sites_brier": _site_map(item, rows[keep], se),
    }


def _site_map(item: dict, rows: np.ndarray, values: np.ndarray) -> dict[str, tuple[int, float]]:
    sites = item["sites"][rows]
    packed = {}
    finite = np.isfinite(values)
    for site in sorted(set(sites[finite].tolist())):
        mask = finite & (sites == site)
        packed[f"{item['target']}|{site}"] = (int(mask.sum()), float(np.sum(values[mask])))
    return packed


def _pair_sites(base: dict[str, tuple[int, float]], other: dict[str, tuple[int, float]]) -> dict[str, tuple[int, float, float]]:
    paired = {}
    for site, (count, total) in base.items():
        if site not in other:
            continue
        _count, other_total = other[site]
        paired[site] = (count, total, other_total)
    return paired


def _choose_omega(bundle: dict, plan_cuts: list[float]) -> tuple[float, str]:
    scores = {omega: [] for omega in OMEGAS}
    lineage = bundle["lineage"]
    for held, code in (("L1", 1), ("L2", 2), ("L4", 4)):
        target = np.flatnonzero(lineage == held)
        train = np.flatnonzero(np.isin(lineage, ["L1", "L2", "L4"]) & (lineage != held))
        y = bundle["ecoff_y"][target].astype(int)
        bins = np.asarray([bundle["spans"][int(i)][0] for i in target])
        rng = default_rng(SeedSequence([20261115, 1, 50, code]))
        try:
            chosen = _draw(y, bins, 50, rng)
        except (RuntimeError, ValueError):
            chosen = None
        if chosen is None:
            continue
        rows_k = target[chosen]
        eval_rows = np.setdiff1d(target, rows_k)
        print("omega search", held, "p", bundle["X"].shape[1], flush=True)
        base = fit_source_ordinal(
            bundle["X"][train], [bundle["spans"][int(i)] for i in train], bundle["n_categories"], maxiter=40
        )
        Xw = np.vstack([bundle["X"][train], bundle["X"][rows_k]])
        spans = [bundle["spans"][int(i)] for i in train] + [bundle["spans"][int(i)] for i in rows_k]
        weights = np.ones(len(Xw))
        for omega in OMEGAS:
            weights[len(train) :] = omega
            fitted = fit_pooled(
                Xw, spans, weights, bundle["n_categories"], base["beta"], base["alpha"], maxiter=20
            )
            probs = _probabilities(bundle["X"][eval_rows] @ fitted["beta"], fitted["alpha"])
            cdf = cdf_at_cuts(probs, plan_cuts)
            scores[omega].append(mean_rps(cdf, bundle["low"][eval_rows], bundle["high"][eval_rows], plan_cuts))
    ranked = []
    for omega, values in scores.items():
        finite = [value for value in values if np.isfinite(value)]
        if finite:
            ranked.append((float(np.mean(finite)), omega))
    if not ranked:
        return 1.0, "fallback_omega_1"
    ranked.sort()
    return float(ranked[0][1]), "source_loso"


def _choose_rho(bundle: dict, plan_cuts: list[float]) -> tuple[float, str]:
    scores = {rho: [] for rho in RHOS}
    lineage = bundle["lineage"]
    for held in ("L1", "L2", "L4"):
        target = np.flatnonzero(lineage == held)
        train = np.flatnonzero(np.isin(lineage, ["L1", "L2", "L4"]) & (lineage != held))
        print("rho search", held, flush=True)
        for rho in RHOS:
            fitted = fit_ecoff_weighted_source(
                bundle["X"][train],
                [bundle["spans"][int(i)] for i in train],
                bundle["ecoff_y"][train].astype(int),
                bundle["comparable"][train],
                bundle["ecoff_alpha_index"],
                bundle["n_categories"],
                rho,
                maxiter=40,
            )
            probs = _probabilities(bundle["X"][target] @ fitted["beta"], fitted["alpha"])
            cdf = cdf_at_cuts(probs, plan_cuts)
            scores[rho].append(mean_rps(cdf, bundle["low"][target], bundle["high"][target], plan_cuts))
    ranked = []
    for rho, values in scores.items():
        finite = [value for value in values if np.isfinite(value)]
        if finite:
            ranked.append((float(np.mean(finite)), rho))
    if not ranked:
        return 0.0, "fallback_rho_0"
    ranked.sort()
    return float(ranked[0][1]), "source_loso"


def _thresholds(item: dict) -> dict:
    lineage = item["lineage"]
    collected_p = []
    collected_y = []
    for held in sorted(set(lineage[item["source"]].tolist())):
        train = item["source"][lineage[item["source"]] != held]
        test = item["source"][lineage[item["source"]] == held]
        fitted = fit_source_ordinal(
            item["X"][train], [item["spans"][int(i)] for i in train], item["n_categories"], maxiter=30
        )
        probs = _probabilities(item["X"][test] @ fitted["beta"], fitted["alpha"])
        cdf = cdf_at_cuts(probs, item["cuts"])
        probability = 1.0 - cdf[:, item["ecoff_index"]]
        keep = item["comparable"][test]
        collected_p.append(probability[keep])
        collected_y.append(item["ecoff_y"][test][keep].astype(int))
    return mondrian_thresholds(np.concatenate(collected_p), np.concatenate(collected_y))


def _choose_ppo_lambda(item, rows_k, folds) -> tuple[float, str]:
    if not folds:
        return 10.0, "fallback_lambda_10_no_folds"
    scored = []
    spans = [item["spans"][int(i)] for i in rows_k]
    for lam in LAMBDAS:
        losses = []
        for train, test in folds:
            if len(train) < 2 or len(test) < 1:
                continue
            delta, glow, ghigh = fit_ppo(
                item["X"][rows_k[train]],
                [spans[int(i)] for i in train],
                item["ordinal"]["beta"],
                item["ordinal"]["alpha"],
                lam,
                item["lower_index"],
                item["upper_index"],
                maxiter=15,
            )
            probs = ppo_probabilities(
                item["X"][rows_k[test]],
                item["ordinal"]["beta"],
                item["ordinal"]["alpha"],
                delta,
                glow,
                ghigh,
                item["lower_index"],
                item["upper_index"],
            )
            cdf = cdf_at_cuts(probs, item["cuts"])
            losses.append(
                mean_rps(
                    cdf,
                    item["low"][rows_k[test]],
                    item["high"][rows_k[test]],
                    item["cuts"],
                )
            )
        finite = [value for value in losses if np.isfinite(value)]
        if finite:
            scored.append((float(np.mean(finite)), lam))
    if not scored:
        return 10.0, "fallback_lambda_10_folds_failed"
    scored.sort()
    return float(scored[0][1]), "inner_cv"


def _choose_weighted_lambda(item, rows_k, folds) -> tuple[float, str]:
    if not folds:
        return 10.0, "fallback_lambda_10_no_folds"
    scored = []
    spans = [item["spans"][int(i)] for i in rows_k]
    y = item["ecoff_y"][rows_k].astype(int)
    labelled = item["comparable"][rows_k]
    for lam in LAMBDAS:
        losses = []
        for train, test in folds:
            if len(train) < 2 or len(test) < 1:
                continue
            beta, delta = fit_l2sp_weighted(
                item["X"][rows_k[train]],
                [spans[int(i)] for i in train],
                y[train],
                labelled[train],
                item["ecoff_alpha_index"],
                item["weighted"]["beta"],
                item["weighted"]["alpha"],
                lam,
                item["rho"],
                maxiter=15,
            )
            probs = _probabilities(delta + item["X"][rows_k[test]] @ beta, item["weighted"]["alpha"])
            cdf = cdf_at_cuts(probs, item["cuts"])
            losses.append(mean_rps(cdf, item["low"][rows_k[test]], item["high"][rows_k[test]], item["cuts"]))
        finite = [value for value in losses if np.isfinite(value)]
        if finite:
            scored.append((float(np.mean(finite)), lam))
    if not scored:
        return 10.0, "fallback_lambda_10_folds_failed"
    scored.sort()
    return float(scored[0][1]), "inner_cv"


def _one_draw(item: dict, rows_k: np.ndarray, eval_rows: np.ndarray, seed: int) -> dict:
    X = item["X"]
    beta = item["ordinal"]["beta"]
    alpha = item["ordinal"]["alpha"]
    spans_k = [item["spans"][int(i)] for i in rows_k]
    eta_source = X @ beta
    out = {}
    out["A0"] = _pack_metrics(item, eval_rows, _probabilities(eta_source[eval_rows], alpha))
    alpha_k = fit_free_thresholds(X[rows_k], spans_k, beta, alpha, maxiter=25)
    out["A1"] = _pack_metrics(item, eval_rows, _probabilities(eta_source[eval_rows], alpha_k))
    location, slope = fit_calibration_slope(eta_source[rows_k], spans_k, alpha, maxiter=25)
    out["A2"] = _pack_metrics(
        item, eval_rows, _probabilities(location + slope * eta_source[eval_rows], alpha)
    )
    loc3, slope3, scale3 = fit_location_scale(eta_source[rows_k], spans_k, alpha, maxiter=20)
    out["A3"] = _pack_metrics(
        item, eval_rows, predict_location_scale(eta_source[eval_rows], alpha, loc3, slope3, scale3)
    )
    y_k = item["ecoff_y"][rows_k].astype(int)
    try:
        folds = cv_folds(y_k, cap=3, seed=20261114 + int(seed))
    except ValueError:
        folds = None
    lam, status = choose_lambda(
        X[rows_k], spans_k, item["low"][rows_k], item["high"][rows_k], item["cuts"], beta, alpha, folds
    )
    beta_k, delta_k = fit_l2sp(X[rows_k], spans_k, beta, alpha, lam, maxiter=25)
    packed = _pack_metrics(item, eval_rows, _probabilities(delta_k + X[eval_rows] @ beta_k, alpha))
    packed["lambda"] = lam
    packed["lambda_status"] = status
    out["A4"] = packed
    weights = np.ones(len(item["source"]) + len(rows_k))
    weights[len(item["source"]) :] = item["omega"]
    pooled = fit_pooled(
        np.vstack([X[item["source"]], X[rows_k]]),
        [item["spans"][int(i)] for i in item["source"]] + spans_k,
        weights,
        item["n_categories"],
        beta,
        alpha,
        maxiter=20,
    )
    out["pooled"] = _pack_metrics(item, eval_rows, _probabilities(X[eval_rows] @ pooled["beta"], pooled["alpha"]))
    k_only = fit_source_ordinal(X[rows_k], spans_k, item["n_categories"], maxiter=40)
    out["k_only"] = _pack_metrics(item, eval_rows, _probabilities(X[eval_rows] @ k_only["beta"], k_only["alpha"]))
    lam_p, status_p = _choose_ppo_lambda(item, rows_k, folds)
    delta_p, glow, ghigh = fit_ppo(
        X[rows_k], spans_k, beta, alpha, lam_p, item["lower_index"], item["upper_index"], maxiter=20
    )
    ppo = _pack_metrics(
        item,
        eval_rows,
        ppo_probabilities(X[eval_rows], beta, alpha, delta_p, glow, ghigh, item["lower_index"], item["upper_index"]),
    )
    ppo["lambda"] = lam_p
    ppo["lambda_status"] = status_p
    out["ppo"] = ppo
    lam_w, status_w = _choose_weighted_lambda(item, rows_k, folds)
    beta_w, delta_w = fit_l2sp_weighted(
        X[rows_k],
        spans_k,
        y_k,
        item["comparable"][rows_k],
        item["ecoff_alpha_index"],
        item["weighted"]["beta"],
        item["weighted"]["alpha"],
        lam_w,
        item["rho"],
        maxiter=20,
    )
    weighted = _pack_metrics(
        item, eval_rows, _probabilities(delta_w + X[eval_rows] @ beta_w, item["weighted"]["alpha"])
    )
    weighted["lambda"] = lam_w
    weighted["lambda_status"] = status_w
    out["ecoff_weighted"] = weighted
    binary_eval = eval_rows[item["comparable"][eval_rows]]
    binary_k = rows_k[item["comparable"][rows_k]]
    y_bin = item["ecoff_y"][binary_k].astype(int)
    if len(binary_k) >= 4 and len(np.unique(y_bin)) == 2:
        probability = predict_with_intercept(X[binary_k], y_bin, X[binary_eval], item["beta_bin"])
        try:
            bfolds = cv_folds(y_bin, cap=3, seed=20261114 + int(seed))
        except ValueError:
            bfolds = None
        blam, bstatus = choose_binary_lambda(X[binary_k], y_bin, item["beta_bin"], bfolds)
        bbeta, bint = fit_binary_l2sp(X[binary_k], y_bin, item["beta_bin"], blam, maxiter=25)
        from scipy.special import expit

        bprob = expit(bint + X[binary_eval] @ bbeta)
    else:
        from scipy.special import expit

        probability = expit(item["intercept_bin"] + X[binary_eval] @ item["beta_bin"])
        bprob = probability
        bstatus = "too_few_labels"
        blam = None
    out["binary_frozen_head"] = {"brier": float(brier(item["ecoff_y"][binary_eval].astype(int), probability))}
    out["binary_l2sp"] = {
        "brier": float(brier(item["ecoff_y"][binary_eval].astype(int), bprob)),
        "lambda": blam,
        "lambda_status": bstatus,
        "sites_brier": _site_map(
            item,
            binary_eval,
            (bprob - item["ecoff_y"][binary_eval].astype(float)) ** 2,
        ),
    }
    out["binary_frozen_head"]["sites_brier"] = _site_map(
        item,
        binary_eval,
        (probability - item["ecoff_y"][binary_eval].astype(float)) ** 2,
    )
    return out


def _summarise(records, targets, k: int) -> dict:
    table = {}
    for arm in ARMS:
        per_seed = []
        components = {name: [] for name in ("ea", "brier", "very_major_error", "major_error", "abstention")}
        ok = True
        for seed in range(1, 21):
            values = []
            comp = {name: [] for name in components}
            for target in targets:
                row = next((item for item in records if item["target"] == target and item["k"] == k and item["seed"] == seed and item["status"] == "ok"), None)
                if row is None or arm not in row["arms"] or row["arms"][arm].get("rps") is None and arm not in ("binary_frozen_head", "binary_l2sp"):
                    ok = False
                    break
                payload = row["arms"][arm]
                if arm in ("binary_frozen_head", "binary_l2sp"):
                    if payload.get("brier") is None:
                        ok = False
                        break
                    values.append(float(payload["brier"]))
                else:
                    values.append(float(payload["rps"]))
                    for name in comp:
                        if payload.get(name) is not None:
                            comp[name].append(float(payload[name]))
            if not ok:
                break
            per_seed.append(float(np.mean(values)))
            for name in components:
                if len(comp[name]) == len(targets):
                    components[name].append(float(np.mean(comp[name])))
        if ok and per_seed and arm not in ("binary_frozen_head", "binary_l2sp"):
            summary = bootstrap_intervals(per_seed, seed=20261114)
            summary["components"] = {
                name: bootstrap_intervals(values, seed=20261114) for name, values in components.items() if len(values) == 20
            }
            summary["interval"] = "seed_bootstrap"
            table[arm] = summary
        elif ok and per_seed:
            summary = bootstrap_intervals(per_seed, seed=20261114)
            summary["brier"] = summary["mean"]
            summary["interval"] = "seed_bootstrap"
            table[arm] = summary
    return table


def _public_arm(payload: dict) -> dict:
    return {key: value for key, value in payload.items() if not key.startswith("sites_")}


def _brant(item: dict) -> list[dict]:
    rows = []
    interest = item["interest_columns"]
    if not interest:
        return rows
    for index, cut in enumerate(item["cuts"]):
        y = []
        keep = []
        for row in item["source"]:
            indicator, known = indicator_and_mask(float(item["low"][row]), float(item["high"][row]), [float(cut)])
            if bool(known[0]):
                keep.append(int(row))
                y.append(float(indicator[0]))
        if len(set(y)) < 2 or len(y) < 20:
            continue
        beta, _intercept = fit_binary_l2sp(
            item["X"][np.asarray(keep)], np.asarray(y), np.zeros(item["X"].shape[1]), 1.0, maxiter=20
        )
        ordinal = item["ordinal"]["beta"]
        for name, column in interest:
            rows.append(
                {
                    "target_source": item["target"],
                    "cut": float(cut),
                    "feature": name,
                    "binary_minus_ordinal": float(beta[column] - ordinal[column]),
                }
            )
    return rows


def _interaction(item: dict, cohort_lineage: np.ndarray) -> dict:
    columns = item["mutation_columns"]
    if not columns:
        return {"status": "mutation_column_absent"}
    mutation = (item["X"][:, columns].sum(axis=1) > 0).astype(float)
    plate = item["X"][:, -1]
    design = np.column_stack(
        [
            plate,
            (cohort_lineage == "L2").astype(float),
            (cohort_lineage == "L3").astype(float),
            (cohort_lineage == "L4").astype(float),
            mutation,
            mutation * (cohort_lineage == "L2"),
            mutation * (cohort_lineage == "L3"),
            mutation * (cohort_lineage == "L4"),
        ]
    )
    fitted = gaussian_interval_model(design, item["log_low"], item["log_high"], penalty=0.0, maxiter=40)
    names = ["plate", "L2", "L3", "L4", "mutation", "mutation_L2", "mutation_L3", "mutation_L4"]
    return {
        "status": "fit",
        "association_only": True,
        "penalty": 0.0,
        "coefficients": {name: float(value) for name, value in zip(names, fitted["beta"], strict=True)},
        "sigma": fitted["sigma"],
        "success": fitted["success"],
    }


def _mean_arm(records, targets, k, arm, key="rps") -> float | None:
    values = []
    for seed in range(1, 21):
        seed_values = []
        for target in targets:
            row = next((item for item in records if item["target"] == target and item["k"] == k and item["seed"] == seed and item["status"] == "ok"), None)
            if row is None or key not in row["arms"].get(arm, {}):
                return None
            seed_values.append(float(row["arms"][arm][key]))
        values.append(float(np.mean(seed_values)))
    return float(np.mean(values)) if values else None


def _maps(records, targets, k, arm, field) -> list[dict]:
    per_seed = []
    for seed in range(1, 21):
        merged = {}
        for target in targets:
            row = next(item for item in records if item["target"] == target and item["k"] == k and item["seed"] == seed and item["status"] == "ok")
            merged.update(row["arms"][arm][field])
        per_seed.append(merged)
    return per_seed


def main() -> None:
    _require_plan_tag()
    plan = yaml.safe_load((ROOT / "config" / "studye2.yaml").read_text(encoding="utf-8"))
    drug = sys.argv[2] if len(sys.argv) > 2 else "EMB"
    if drug not in ("EMB", "MXF", "LEV"):
        raise SystemExit("Refusing: Study E2 drugs are EMB, MXF and LEV.")
    phenotypes = read_table(assert_development_path(RAW / "cryptic" / "UKMYC_PHENOTYPES.parquet"))
    plates = read_table(assert_development_path(RAW / "cryptic" / "UKMYC_PLATES.parquet"))
    genomes = read_table(assert_development_path(RAW / "cryptic" / "GENOMES.parquet"))
    wgs = read_table(assert_development_path(RAW / "cryptic" / "WGS_SAMPLES.parquet"))
    layout_path = assert_development_path(RAW / "cryptic" / "PLATE_LAYOUT.parquet")
    import pandas as pd
    from core.audit import assert_table_allowed

    assert_table_allowed(layout_path)
    layout = pd.read_parquet(layout_path)
    wells = _wells(layout, drug)
    cuts = [float(value) for value in wells["points"]]
    ecoff = float(plan["ecoff_mg_l"][drug])
    cohort, counts = build_cohort(drug, ecoff, phenotypes, plates, genomes, wgs)
    context = _context(drug, cohort)
    lineage = cohort["LINEAGE_CODE"].astype(str).to_numpy()
    low = cohort["_low"].to_numpy(dtype=float)
    high = cohort["_high"].to_numpy(dtype=float)
    spans = _spans(low, high, cuts)
    table = category_table(cuts)
    ecoff_index = cuts.index(ecoff)
    ecoff_alpha_index = min(ecoff_index + 1, table["n_categories"] - 2)
    search_rows = np.flatnonzero(np.isin(lineage, ["L1", "L2", "L4"]))
    print("matrix search", drug, flush=True)
    X_search, _features_search = _matrix(context, cohort, search_rows)
    bundle = {
        "X": X_search,
        "lineage": lineage,
        "spans": spans,
        "low": low,
        "high": high,
        "ecoff_y": (cohort["ECOFF_CALL"] == "R").to_numpy(),
        "comparable": cohort["ECOFF_CALL"].isin(["R", "S"]).to_numpy(),
        "n_categories": table["n_categories"],
        "ecoff_alpha_index": ecoff_alpha_index,
    }
    omega, omega_status = _choose_omega(bundle, cuts)
    rho, rho_status = _choose_rho(bundle, cuts)
    print("chosen", drug, "omega", omega, omega_status, "rho", rho, rho_status, flush=True)
    items = []
    for target in ("L2", "L4", "L3"):
        source = np.flatnonzero(lineage != target)
        target_rows = np.flatnonzero(lineage == target)
        print("matrix", drug, target, flush=True)
        X, features = _matrix(context, cohort, source)
        ordinal = fit_source_ordinal(X[source], [spans[int(i)] for i in source], table["n_categories"], maxiter=40)
        weighted = fit_ecoff_weighted_source(
            X[source],
            [spans[int(i)] for i in source],
            bundle["ecoff_y"][source].astype(int),
            bundle["comparable"][source],
            ecoff_alpha_index,
            table["n_categories"],
            rho,
            maxiter=40,
        )
        binary_rows = source[bundle["comparable"][source]]
        beta_bin, intercept_bin = fit_logistic(
            X[binary_rows], bundle["ecoff_y"][binary_rows].astype(int), C=1.0, l1_ratio=0.5, max_iter=200, seed=20261110
        )
        interest = []
        mutation_columns = []
        for column, record in features.iterrows():
            gene = str(record.get("gene", ""))
            amino = record.get("amino_acid")
            name = str(record.get("feature_id"))
            try:
                amino_number = None if amino is None or (isinstance(amino, float) and np.isnan(amino)) else int(amino)
            except (TypeError, ValueError):
                amino_number = None
            match = (drug == "EMB" and gene.casefold() == "embb" and amino_number == 306) or (
                drug in ("MXF", "LEV") and gene.casefold() == "gyra" and amino_number in (90, 94)
            )
            if match:
                interest.append((name, int(column)))
                mutation_columns.append(int(column))
        interest.append(("plate_UKMYC6", X.shape[1] - 1))
        item = {
            "target": target,
            "source": source,
            "target_rows": target_rows,
            "X": X,
            "spans": spans,
            "low": low,
            "high": high,
            "log_low": np.asarray([_log_bounds(float(a), float(b))[0] for a, b in zip(low, high, strict=True)]),
            "log_high": np.asarray([_log_bounds(float(a), float(b))[1] for a, b in zip(low, high, strict=True)]),
            "lineage": lineage,
            "sites": cohort["SITEID"].astype(str).to_numpy(),
            "ecoff_y": bundle["ecoff_y"],
            "comparable": bundle["comparable"],
            "cuts": cuts,
            "ecoff_index": ecoff_index,
            "ecoff_alpha_index": ecoff_alpha_index,
            "n_categories": table["n_categories"],
            "ordinal": ordinal,
            "weighted": weighted,
            "beta_bin": beta_bin,
            "intercept_bin": intercept_bin,
            "omega": omega,
            "rho": rho,
            "lower_index": adjacent_cut_indices(len(ordinal["alpha"]), ecoff_index)[0],
            "upper_index": adjacent_cut_indices(len(ordinal["alpha"]), ecoff_index)[1],
            "interest_columns": interest,
            "mutation_columns": mutation_columns,
        }
        thresholds = _thresholds(item)
        item["t_s"] = thresholds["t_s"]
        item["t_r"] = thresholds["t_r"]
        item["threshold_meta"] = thresholds
        print("thresholds", drug, target, thresholds, flush=True)
        items.append(item)
    records = []
    for item in items:
        y = item["ecoff_y"][item["target_rows"]].astype(int)
        bins = np.asarray([item["spans"][int(i)][0] for i in item["target_rows"]])
        for k in (10, 25, 50, 100):
            for seed in range(1, 21):
                rng = default_rng(SeedSequence([20261114, seed, k, int(item["target"][1])]))
                try:
                    chosen = _draw(y, bins, k, rng)
                except (RuntimeError, ValueError):
                    chosen = None
                if chosen is None:
                    records.append({"target": item["target"], "k": k, "seed": seed, "status": "skipped", "arms": {}})
                    continue
                rows_k = item["target_rows"][chosen]
                eval_rows = np.setdiff1d(item["target_rows"], rows_k)
                arms = _one_draw(item, rows_k, eval_rows, seed)
                records.append({"target": item["target"], "k": k, "seed": seed, "status": "ok", "n_eval": int(len(eval_rows)), "arms": arms})
                if seed in (1, 20):
                    print(drug, item["target"], "k", k, "seed", seed, "A0", arms["A0"]["rps"], "A4", arms["A4"]["rps"], flush=True)
    selection = _summarise(records, ["L2", "L4"], 50)
    eligible = [name for name in BASELINES if name in selection]
    if not eligible:
        raise SystemExit("No equal-information baseline completed on L2 and L4.")
    baseline = sorted(eligible, key=lambda name: (selection[name]["mean"], BASELINES.index(name)))[0]
    candidate = sorted((name for name in CANDIDATES if name in selection), key=lambda name: (selection[name]["mean"], CANDIDATES.index(name)))[0]
    ratio_maps = []
    for seed in range(1, 21):
        merged = {}
        for target in ("L2", "L4"):
            row = next(item for item in records if item["target"] == target and item["k"] == 50 and item["seed"] == seed)
            paired = _pair_sites(row["arms"][baseline]["sites_rps"], row["arms"][candidate]["sites_rps"])
            merged.update(paired)
        ratio_maps.append(merged)
    primary = wild_cluster_statistic(ratio_maps)
    primary["leave_one_site_out"] = leave_one_site_range(ratio_maps)
    point = _mean_arm(records, ["L2", "L4"], 50, baseline) 
    cand = _mean_arm(records, ["L2", "L4"], 50, candidate)
    primary["point_reduction"] = None if not point else (point - cand) / point
    primary["absolute_reduction"] = None if point is None else point - cand
    primary["absolute_margin"] = None if point is None else 0.05 * point
    primary["baseline"] = baseline
    primary["candidate"] = candidate
    lower = primary["ci95"][0]
    primary["clears_margin"] = bool(
        primary.get("interval") == "wild_cluster_rademacher"
        and primary["point_reduction"] is not None
        and primary["point_reduction"] >= 0.05
        and lower is not None
        and lower > 0.05
    )
    noninferiority = {}
    for binary_name in ("binary_frozen_head", "binary_l2sp"):
        maps = []
        for seed in range(1, 21):
            merged = {}
            for target in ("L2", "L4"):
                row = next(item for item in records if item["target"] == target and item["k"] == 50 and item["seed"] == seed)
                merged.update(_pair_sites(row["arms"][binary_name]["sites_brier"], row["arms"][candidate]["sites_brier"]))
            maps.append(merged)
        interval = wild_cluster_statistic(maps, kind="difference")
        upper = interval["ci95"][1]
        interval["within_margin"] = bool(upper is not None and upper <= 0.005 and interval.get("interval") == "wild_cluster_rademacher")
        interval["binary"] = binary_name
        noninferiority[binary_name] = interval
    noninferiority["passes"] = all(block["within_margin"] for block in noninferiority.values() if isinstance(block, dict) and "within_margin" in block)
    shares = {}
    rps0 = _mean_arm(records, ["L2", "L4"], 50, "A0")
    rps4 = _mean_arm(records, ["L2", "L4"], 50, "A4")
    for arm in ("A1", "A2", "A3"):
        shares[arm] = ablation_share(rps0, _mean_arm(records, ["L2", "L4"], 50, arm), rps4)
    by_k = {}
    for k in (10, 25, 50, 100):
        by_k[str(k)] = {
            "selection_L2_L4": _summarise(records, ["L2", "L4"], k),
            "descriptive_L3_already_seen_in_Study_E": _summarise(records, ["L3"], k),
        }
    l3_point_base = _mean_arm(records, ["L3"], 50, baseline)
    l3_point_cand = _mean_arm(records, ["L3"], 50, candidate)
    payload = {
        "label": "STUDY_E2",
        "drug": drug,
        "sealed_files_opened": False,
        "stamps": now_stamps(),
        "l3_label": "already seen in Study E, not a clean confirmation",
        "omega": omega,
        "omega_status": omega_status,
        "rho": rho,
        "rho_status": rho_status,
        "thresholds": {item["target"]: item["threshold_meta"] for item in items},
        "cohort_rows": counts.get("rows"),
        "selection_k50": selection,
        "primary_L2_L4": primary,
        "noninferiority_L2_L4": noninferiority,
        "ablation_shares_L2_L4_k50": shares,
        "by_k": by_k,
        "descriptive_L3_k50": {
            "label": "already seen in Study E, not a clean confirmation",
            "baseline": baseline,
            "candidate": candidate,
            "baseline_rps": l3_point_base,
            "candidate_rps": l3_point_cand,
            "relative_reduction": None if not l3_point_base else (l3_point_base - l3_point_cand) / l3_point_base,
        },
        "brant_type": [row for item in items for row in _brant(item)],
        "interaction": _interaction(items[0], lineage),
        "side_arm_negative_control": {
            item["target"]: _side(
                {
                    "source": item["source"],
                    "comparable": item["comparable"],
                    "ecoff_y": item["ecoff_y"],
                    "X": item["X"],
                    "target_rows": item["target_rows"],
                }
            )
            for item in items
        },
    }
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / f"{drug}.json").write_text(json.dumps(payload, indent=2, sort_keys=True, default=str) + "\n", encoding="utf-8")
    public = []
    for record in records:
        public.append(
            {
                "target": record["target"],
                "k": record["k"],
                "seed": record["seed"],
                "status": record["status"],
                "n_eval": record.get("n_eval"),
                "arms": {name: _public_arm(arm) for name, arm in record.get("arms", {}).items()},
            }
        )
    (OUT / f"{drug}_draws.json").write_text(json.dumps(public, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print("primary", drug, baseline, candidate, "clears", primary["clears_margin"], "noninferiority", noninferiority["passes"], flush=True)


if __name__ == "__main__":
    main()
