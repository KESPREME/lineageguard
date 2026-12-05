"""Study E dev runner. Refuses to fit unless the tag studyE-plan exists.

No sealed path is read. Evaluation draws are not used to choose lambda or tau.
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
import pandas as pd
import yaml
from numpy.random import SeedSequence, default_rng
from sklearn.model_selection import StratifiedKFold, train_test_split

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from core.audit import assert_table_allowed  # noqa: E402
from core.paths import RAW, assert_development_path  # noqa: E402
from core.timeutil import now_stamps  # noqa: E402
from data_build.dedup import deduplicate  # noqa: E402
from data_build.io_tables import read_table  # noqa: E402
from data_build.labels import LINEAGE_MAP  # noqa: E402
from data_build.mic import ecoff_call, parse_mic_interval  # noqa: E402
from eval.metrics import brier  # noqa: E402
from eval.studyd import cv_folds, predict_with_intercept, sample_k  # noqa: E402
from eval.studye import (  # noqa: E402
    apply_bcts,
    bbse_prior,
    binary_brier,
    category_table,
    cdf_at_cuts,
    confusion_from_predictions,
    ecoff_probability,
    essential_agreement,
    finite_concentrations,
    fit_bcts,
    fit_gaussian_shift,
    fit_l2sp,
    fit_shift,
    fit_source_ordinal,
    gaussian_cdf,
    gaussian_interval_model,
    lineage_cluster_relative,
    mean_rps,
    median_category,
    mlls_prior,
    observation_span,
    predict_probs,
    ranked_probability_rows,
    shifted_binary,
    site_cluster_relative,
    triage_calls,
    very_major_and_abstention,
    choose_lambda,
)
from features.alleles import Locus  # noqa: E402
from features.catalogue import load_graded_list_named  # noqa: E402
from features.matrix import build_matrix  # noqa: E402
from features.who_map import load_genome, map_catalogue, token_grade_lookup  # noqa: E402
from models.logistic import fit_logistic  # noqa: E402
from scripts.stage2_pilot import _mutations  # noqa: E402

OUT = ROOT / "outputs" / "stage9"
DRUGS = ("EMB", "MXF", "LEV")


def _plan() -> dict:
    tags = subprocess.check_output(["git", "tag", "--list", "studyE-plan"], cwd=ROOT, text=True).strip()
    if tags != "studyE-plan":
        raise SystemExit("Refusing: tag studyE-plan is missing. No Study E fit is started.")
    return yaml.safe_load((ROOT / "config" / "studye.yaml").read_text(encoding="utf-8"))


def _wells(layout: pd.DataFrame, drug: str) -> dict:
    frame = layout.reset_index() if "DRUG" not in layout.columns else layout
    found = {}
    for design in ("UKMYC5", "UKMYC6"):
        part = frame[(frame["DRUG"] == drug) & (frame["PLATEDESIGN"] == design)]
        found[design] = [str(value) for value in part.sort_values("DILUTION")["CONC"].tolist()]
    points = sorted(set(finite_concentrations(found["UKMYC5"]) + finite_concentrations(found["UKMYC6"])))
    return {"by_design": found, "points": points, "designs_differ": found["UKMYC5"] != found["UKMYC6"]}


def _log_bounds(low: float, high: float) -> tuple[float, float]:
    def convert(value: float) -> float:
        if not np.isfinite(value):
            return value
        if value <= 0:
            return float("-inf")
        return float(np.log2(value))

    return convert(low), convert(high)


def build_cohort(drug: str, ecoff: float, phenotypes, plates, genomes, wgs) -> tuple[pd.DataFrame, dict]:
    counts: dict[str, int] = {}
    rows = phenotypes.reset_index() if "DRUG" not in phenotypes.columns else phenotypes.copy()
    rows = rows[rows["DRUG"] == drug].copy()
    counts["phenotype_rows"] = int(len(rows))

    def drop(mask: pd.Series, reason: str) -> None:
        nonlocal rows
        counts[reason] = int((~mask).sum())
        rows = rows.loc[mask].copy()

    drop(rows["READINGDAY"] == 14, "excluded_not_day14")
    drop(rows["PLATEDESIGN"].isin(["UKMYC5", "UKMYC6"]), "excluded_not_ukmyc")
    drop(rows["PHENOTYPE_QUALITY"] == "HIGH", "excluded_quality_not_high")
    parsed = [parse_mic_interval(value) for value in rows["MIC"]]
    rows = rows.copy()
    rows["_low"] = [None if item is None else item[0] for item in parsed]
    rows["_high"] = [None if item is None else item[1] for item in parsed]
    drop(rows["_low"].notna(), "excluded_mic_unparsed")
    plate_cols = ["UNIQUEID", "TRUST_PHENOTYPES", "DUPLICATED_IMAGE", "SUBJID", "SITEID", "ISOLATENO"]
    plate_day = plates.loc[plates["READINGDAY"] == 14, [column for column in plate_cols if column in plates.columns or True]]
    plate_day = plates.reset_index() if "UNIQUEID" not in plates.columns else plates
    plate_day = plate_day.loc[plate_day["READINGDAY"] == 14, plate_cols]
    rows = rows.merge(plate_day, on="UNIQUEID", how="left", suffixes=("", "_plate"))
    drop(rows["TRUST_PHENOTYPES"].notna(), "excluded_no_plate")
    drop(rows["TRUST_PHENOTYPES"] == True, "excluded_untrusted")  # noqa: E712
    drop(rows["DUPLICATED_IMAGE"] == False, "excluded_duplicated_image")  # noqa: E712
    genome_cols = ["UNIQUEID", "SPECIES", "N_LINEAGES", "LINEAGE"]
    genomes_frame = genomes.reset_index() if "UNIQUEID" not in genomes.columns else genomes
    rows = rows.merge(genomes_frame[genome_cols], on="UNIQUEID", how="left")
    drop(rows["LINEAGE"].notna(), "excluded_no_genome")
    drop(rows["SPECIES"] == "M. tuberculosis", "excluded_not_m_tuberculosis")
    drop(rows["N_LINEAGES"].fillna(0).astype(int) < 2, "excluded_n_lineages_ge_2")
    drop(~rows["LINEAGE"].isin(["mixed"]), "excluded_mixed_lineage_call")
    drop(rows["LINEAGE"].isin(LINEAGE_MAP), "excluded_not_L1_L4")
    rows["LINEAGE_CODE"] = rows["LINEAGE"].map(LINEAGE_MAP)
    rows["ECOFF_CALL"] = [ecoff_call(value, ecoff) for value in rows["MIC"]]
    counts["straddle"] = int((rows["ECOFF_CALL"] == "straddle").sum())
    counts["left_censored_before_dedup"] = int(rows["MIC"].astype(str).str.startswith("<").sum())
    counts["right_censored_before_dedup"] = int(rows["MIC"].astype(str).str.startswith(">").sum())
    counts["exact_before_dedup"] = int(len(rows) - counts["left_censored_before_dedup"] - counts["right_censored_before_dedup"])
    rows["REPORTED_BINARY"] = rows["BINARY_PHENOTYPE"]
    rows["BINARY_PHENOTYPE"] = rows["ECOFF_CALL"]
    wgs_frame = wgs.reset_index() if "UNIQUEID" not in wgs.columns else wgs
    cohort, dedup_counts = deduplicate(rows, wgs_frame)
    counts.update(dedup_counts)
    mic = cohort["MIC"].astype(str)
    counts["left_censored"] = int(mic.str.startswith("<").sum())
    counts["right_censored"] = int(mic.str.startswith(">").sum())
    counts["exact"] = int(len(cohort) - counts["left_censored"] - counts["right_censored"])
    counts["straddle"] = int((cohort["ECOFF_CALL"] == "straddle").sum())
    by_lineage = {}
    for code, part in cohort.groupby("LINEAGE_CODE"):
        by_lineage[str(code)] = {
            "n": int(len(part)),
            "R": int((part["ECOFF_CALL"] == "R").sum()),
            "S": int((part["ECOFF_CALL"] == "S").sum()),
            "straddle": int((part["ECOFF_CALL"] == "straddle").sum()),
            "ukmyc5": int((part["PLATEDESIGN"] == "UKMYC5").sum()),
            "ukmyc6": int((part["PLATEDESIGN"] == "UKMYC6").sum()),
        }
    counts["by_lineage"] = by_lineage
    counts["rows"] = int(len(cohort))
    return cohort.reset_index(drop=True), counts


def _genes(entry: dict) -> tuple[list[str], dict[str, Locus]]:
    genes = []
    loci = {}
    for gene, spec in entry["gene_coordinates"].items():
        coord = spec["coordinates"]
        if coord == "UNVERIFIED" or not isinstance(coord, dict):
            continue
        genes.append(gene)
        loci[gene] = Locus(gene=gene, start=int(coord["start"]), end=int(coord["end"]), strand=str(coord["strand"]))
    return sorted(genes), loci


def _spans(lows, highs, cuts) -> list[tuple[int, int]]:
    spans = []
    for low, high in zip(lows, highs, strict=True):
        span = observation_span(float(low), float(high), cuts)
        if span is None:
            span = (0, len(cuts) + 1)
        spans.append(span)
    return spans


def _draw(y_binary: np.ndarray, bins: np.ndarray, k: int, rng) -> np.ndarray | None:
    for _ in range(50):
        chosen = sample_k(y_binary, k, rng)
        if len(np.unique(bins[chosen])) >= 2:
            return chosen
    return None


def _site_sums(sites: np.ndarray, scores: np.ndarray) -> dict[str, tuple[int, float]]:
    packed = {}
    finite = np.isfinite(scores)
    for site in sorted(set(sites[finite].tolist())):
        mask = finite & (sites == site)
        packed[str(site)] = (int(mask.sum()), float(np.nansum(scores[mask])))
    return packed


def _prepare_drug(plan: dict, drug: str, cohort: pd.DataFrame, cuts: list[float]) -> list[dict]:
    study = yaml.safe_load((ROOT / "config" / "study.yaml").read_text(encoding="utf-8"))
    classes = yaml.safe_load((ROOT / "config" / "gene_classes.yaml").read_text(encoding="utf-8"))
    gene_classes = {name: spec["gene_class"] for name, spec in classes["classes"].items()}
    inventory = json.loads((ROOT / "outputs" / "stage6" / "inventory.json").read_text(encoding="utf-8"))
    entry = inventory["drugs"][drug]
    genes, loci = _genes(entry)
    genome = load_genome(assert_development_path(RAW / "cryptic" / "NC_000962.3.fasta"))
    catalogue = load_graded_list_named(
        assert_development_path(RAW / "who" / "web_annex_b.bin"),
        {entry["who_name"]: drug},
    )
    mutations = _mutations(genes, set(cohort["UNIQUEID"].astype(str)))
    mapped = map_catalogue(catalogue, mutations, loci, genome)
    grades, _conflicts = token_grade_lookup(mapped["rows"], catalogue)
    ecoff = float(plan["ecoff_mg_l"][drug])
    table = category_table(cuts)
    border = 1 + cuts.index(ecoff)
    items = []
    lineage = cohort["LINEAGE_CODE"].astype(str).to_numpy()
    sites = cohort["SITEID"].astype(str).to_numpy()
    low = cohort["_low"].to_numpy(dtype=float)
    high = cohort["_high"].to_numpy(dtype=float)
    ecoff_y = (cohort["ECOFF_CALL"] == "R").to_numpy()
    comparable = cohort["ECOFF_CALL"].isin(["R", "S"]).to_numpy()
    log_low = np.asarray([_log_bounds(float(a), float(b))[0] for a, b in zip(low, high, strict=True)])
    log_high = np.asarray([_log_bounds(float(a), float(b))[1] for a, b in zip(low, high, strict=True)])
    for target in ("L2", "L4", "L3", "L1"):
        source = np.flatnonzero(lineage != target)
        target_rows = np.flatnonzero(lineage == target)
        spans = _spans(low, high, cuts)
        print("matrix", drug, target, flush=True)
        built = build_matrix(
            mutations,
            cohort,
            drug=drug,
            grades=grades,
            gene_classes=gene_classes,
            af_threshold=float(study["features"]["allele_frequency_primary"]),
            min_carriers=int(study["features"]["min_carriers"]),
            linkage_r=float(study["features"]["linkage_abs_r"]),
            genes=genes,
            loci=loci,
            genome=genome,
            carrier_rows=source,
        )
        mask = built["X"][source].sum(axis=0) >= int(study["features"]["min_carriers"])
        if not np.any(mask):
            mask = np.ones(built["X"].shape[1], dtype=bool)
        X = built["X"][:, mask]
        print("fit", drug, target, "n_source", len(source), "p", int(mask.sum()), flush=True)
        ordinal = fit_source_ordinal(X[source], [spans[int(i)] for i in source], table["n_categories"])
        hold_train, hold_test = train_test_split(
            source, test_size=0.2, random_state=20261114, stratify=ecoff_y[source]
        )
        hold_model = fit_source_ordinal(X[hold_train], [spans[int(i)] for i in hold_train], table["n_categories"])
        hold_probs = predict_probs(X[hold_test], hold_model["beta"], hold_model["alpha"])
        tau = 0.5
        for candidate in plan["metrics"]["secondary"]["triage"]["tau_grid"]:
            calls = triage_calls(hold_probs, border, float(candidate))
            keep = comparable[hold_test]
            stats = very_major_and_abstention(calls[keep], ecoff_y[hold_test][keep].astype(int))
            if np.isfinite(stats["very_major_error"]) and stats["very_major_error"] <= 0.05:
                tau = float(candidate)
                break
        binary_rows = source[comparable[source]]
        beta_bin, intercept_bin = fit_logistic(
            X[binary_rows],
            ecoff_y[binary_rows].astype(int),
            C=1.0,
            l1_ratio=0.5,
            max_iter=200,
            tol=float(study["model"].get("tol", 1e-3)),
            seed=20261110,
        )
        gaussian = gaussian_interval_model(X[source], log_low[source], log_high[source])
        items.append(
            {
                "drug": drug,
                "target": target,
                "X": X,
                "source": source,
                "target_rows": target_rows,
                "low": low,
                "high": high,
                "log_low": log_low,
                "log_high": log_high,
                "spans": spans,
                "lineage": lineage,
                "sites": sites,
                "ecoff_y": ecoff_y,
                "comparable": comparable,
                "cuts": cuts,
                "border": border,
                "table": table,
                "ordinal": ordinal,
                "tau": tau,
                "beta_bin": beta_bin,
                "intercept_bin": intercept_bin,
                "gaussian": gaussian,
                "log_cuts": np.log2(np.asarray(cuts, dtype=float)),
            }
        )
    return items


def _score_item(item: dict, plan: dict) -> list[dict]:
    records = []
    target_rows = item["target_rows"]
    y = item["ecoff_y"][target_rows].astype(int)
    bins = np.asarray([span[0] for span in (item["spans"][int(i)] for i in target_rows)])
    k_values = [int(value) for value in plan["k"]]
    for k in k_values:
        for seed in range(1, int(plan["seeds"]) + 1):
            rng = default_rng(SeedSequence([20261114, seed, k, int(item["target"][1])]))
            try:
                chosen = _draw(y, bins, k, rng)
            except (RuntimeError, ValueError):
                chosen = None
            if chosen is None:
                records.append({"target": item["target"], "k": k, "seed": seed, "status": "skipped"})
                continue
            rows_k = target_rows[chosen]
            eval_rows = np.setdiff1d(target_rows, rows_k, assume_unique=False)
            scored = _one_draw(item, rows_k, eval_rows, seed)
            scored.update({"target": item["target"], "k": k, "seed": seed, "status": "ok", "n_eval": int(len(eval_rows))})
            records.append(scored)
            if seed == 1 or seed == 20:
                print(item["drug"], item["target"], "k", k, "seed", seed, "rps", scored["ordinal_source"]["rps"], flush=True)
    return records


def _one_draw(item: dict, rows_k: np.ndarray, eval_rows: np.ndarray, seed: int) -> dict:
    X = item["X"]
    cuts = item["cuts"]
    alpha = item["ordinal"]["alpha"]
    beta = item["ordinal"]["beta"]
    spans_k = [item["spans"][int(i)] for i in rows_k]
    out = {}
    probs = predict_probs(X[eval_rows], beta, alpha)
    out["ordinal_source"] = _pack(item, eval_rows, probs)
    delta = fit_shift(X[rows_k], spans_k, beta, alpha)
    out["ordinal_shift"] = _pack(item, eval_rows, predict_probs(X[eval_rows], beta, alpha, delta))
    out["ordinal_shift"]["delta"] = delta
    y_k = item["ecoff_y"][rows_k].astype(int)
    folds = None
    try:
        folds = cv_folds(y_k, cap=3, seed=20261114 + int(seed))
    except ValueError:
        folds = None
    lam, status = choose_lambda(
        X[rows_k], spans_k, item["low"][rows_k], item["high"][rows_k], cuts, beta, alpha, folds
    )
    beta_k, delta_k = fit_l2sp(X[rows_k], spans_k, beta, alpha, lam)
    packed = _pack(item, eval_rows, predict_probs(X[eval_rows], beta_k, alpha, delta_k))
    packed["lambda"] = lam
    packed["lambda_status"] = status
    out["ordinal_l2sp"] = packed
    out["mode_signature"] = _mode(item, rows_k, eval_rows)
    cdf = gaussian_cdf(X[eval_rows], item["gaussian"], item["log_cuts"])
    out["gaussian_interval"] = _from_cdf(item, eval_rows, cdf)
    mu = item["gaussian"]["intercept"] + X[rows_k] @ item["gaussian"]["beta"]
    shift = fit_gaussian_shift(item["log_low"][rows_k], item["log_high"][rows_k], mu, item["gaussian"]["sigma"])
    out["gaussian_shift"] = _from_cdf(item, eval_rows, gaussian_cdf(X[eval_rows], item["gaussian"], item["log_cuts"], shift))
    binary_eval = eval_rows[item["comparable"][eval_rows]]
    binary_k = rows_k[item["comparable"][rows_k]]
    if len(binary_k) >= 2 and len(np.unique(item["ecoff_y"][binary_k])) == 2:
        probability = predict_with_intercept(
            X[binary_k], item["ecoff_y"][binary_k].astype(int), X[binary_eval], item["beta_bin"]
        )
    else:
        probability = expit_source(X[binary_eval], item["beta_bin"], item["intercept_bin"])
    out["binary_frozen_head"] = {
        "brier": binary_brier(item["ecoff_y"][binary_eval].astype(int), probability) if len(binary_eval) else None
    }
    return out


def expit_source(X, beta, intercept):
    from scipy.special import expit

    return expit(intercept + X @ beta)


def _pack(item: dict, rows: np.ndarray, probs: np.ndarray) -> dict:
    cdf = cdf_at_cuts(probs, item["cuts"])
    scores = ranked_probability_rows(cdf, item["low"][rows], item["high"][rows], item["cuts"])
    pred = median_category(probs)
    spans = [item["spans"][int(i)] for i in rows]
    keep = item["comparable"][rows]
    probability = ecoff_probability(cdf[:, item["cuts"].index(float(item["cuts"][item["border"] - 1]))])
    calls = triage_calls(probs, item["border"], item["tau"])
    triage = very_major_and_abstention(calls[keep], item["ecoff_y"][rows][keep].astype(int))
    return {
        "rps": float(np.nanmean(scores)),
        "ea": essential_agreement(pred, spans),
        "brier": binary_brier(item["ecoff_y"][rows][keep].astype(int), probability[keep]) if np.any(keep) else None,
        "very_major_error": triage["very_major_error"],
        "abstention": triage["abstention"],
        "site_source": _site_sums(item["sites"][rows], scores),
        "site_rows": rows,
        "scores": scores,
    }


def _from_cdf(item: dict, rows: np.ndarray, cdf: np.ndarray) -> dict:
    scores = ranked_probability_rows(cdf, item["low"][rows], item["high"][rows], item["cuts"])
    keep = item["comparable"][rows]
    ecoff_index = item["cuts"].index(float(item["cuts"][item["border"] - 1]))
    probability = ecoff_probability(cdf[:, ecoff_index])
    # Median on the log2 scale mapped to the nearest point category, then shifted by one for the left tail.
    # The Gaussian CDF does not carry category probabilities, so EA uses the cut where CDF crosses 0.5.
    pred = np.argmax(cdf >= 0.5, axis=1) + 1
    pred[cdf[:, 0] >= 0.5] = 1
    below = cdf[:, 0] < 0.5
    pred = np.where(np.all(cdf < 0.5, axis=1), len(item["cuts"]) + 1, pred)
    pred = np.where(cdf[:, 0] >= 0.5, 0, pred)
    spans = [item["spans"][int(i)] for i in rows]
    return {
        "rps": float(np.nanmean(scores)),
        "ea": essential_agreement(pred, spans),
        "brier": binary_brier(item["ecoff_y"][rows][keep].astype(int), probability[keep]) if np.any(keep) else None,
        "site_source": _site_sums(item["sites"][rows], scores),
        "scores": scores,
    }


def _mode(item: dict, rows_k: np.ndarray, eval_rows: np.ndarray) -> dict:
    cuts = item["cuts"]
    source = item["source"]
    exact = []
    for row in source:
        low = float(item["low"][row])
        high = float(item["high"][row])
        if np.isfinite(low) and abs(low - high) <= 1e-8:
            exact.append(row)
    counts: dict[bytes, list[int]] = {}
    global_counts: dict[int, int] = {}
    for row in exact:
        span = item["spans"][int(row)]
        if span[0] != span[1]:
            continue
        key = np.packbits(item["X"][row] > 0).tobytes()
        counts.setdefault(key, []).append(span[0])
        global_counts[span[0]] = global_counts.get(span[0], 0) + 1
    modes = {}
    for key, values in counts.items():
        modes[key] = sorted(values, key=lambda value: (-values.count(value), value))[0]
    fallback = sorted(global_counts, key=lambda value: (-global_counts[value], value))[0] if global_counts else 0
    n_cat = item["table"]["n_categories"]
    probs = np.zeros((len(eval_rows), n_cat))
    for index, row in enumerate(eval_rows):
        key = np.packbits(item["X"][row] > 0).tobytes()
        choice = modes.get(key, fallback)
        probs[index, choice] = 1.0
    return _pack(item, eval_rows, probs)


def _summarise(records: list[dict], targets: list[str], arms: list[str], k: int) -> dict:
    from eval.studyd import bootstrap_intervals

    table = {}
    for arm in arms:
        per_seed = []
        components = {name: [] for name in ("ea", "brier", "very_major_error", "abstention")}
        ok = True
        for seed in range(1, 21):
            values = []
            comp = {name: [] for name in components}
            for target in targets:
                row = next((item for item in records if item["target"] == target and item["k"] == k and item["seed"] == seed), None)
                if row is None or row.get("status") != "ok" or arm not in row or "rps" not in row[arm]:
                    ok = False
                    break
                values.append(float(row[arm]["rps"]))
                for name in comp:
                    if row[arm].get(name) is not None:
                        comp[name].append(float(row[arm][name]))
            if not ok:
                break
            per_seed.append(float(np.mean(values)))
            for name in components:
                if len(comp[name]) == len(targets):
                    components[name].append(float(np.mean(comp[name])))
        if ok and per_seed:
            summary = bootstrap_intervals(per_seed, seed=20261114)
            summary["components"] = {
                name: bootstrap_intervals(values, seed=20261114)
                for name, values in components.items()
                if len(values) == 20
            }
            summary["interval"] = "seed_bootstrap"
            table[arm] = summary
        elif arm == "binary_frozen_head":
            briers = []
            complete = True
            for seed in range(1, 21):
                values = []
                for target in targets:
                    row = next((item for item in records if item["target"] == target and item["k"] == k and item["seed"] == seed), None)
                    if row is None or row.get("status") != "ok" or row.get(arm, {}).get("brier") is None:
                        complete = False
                        break
                    values.append(float(row[arm]["brier"]))
                if not complete:
                    break
                briers.append(float(np.mean(values)))
            if complete and briers:
                summary = bootstrap_intervals(briers, seed=20261114)
                summary["interval"] = "seed_bootstrap"
                summary["brier"] = summary["mean"]
                table[arm] = summary
    return table


def _relative(records, targets, arm, k) -> dict:
    per_seed_sites = []
    point = []
    for seed in range(1, 21):
        merged: dict[str, tuple[int, float, float]] = {}
        seed_point_i = []
        seed_point_a = []
        for target in targets:
            row = next(item for item in records if item["target"] == target and item["k"] == k and item["seed"] == seed)
            base = row["ordinal_source"]
            other = row[arm]
            seed_point_i.append(float(base["rps"]))
            seed_point_a.append(float(other["rps"]))
            for site, (n1, sum1) in base["site_source"].items():
                if site not in other["site_source"]:
                    continue
                _n2, sum2 = other["site_source"][site]
                merged[f"{target}:{site}"] = (n1, sum1, sum2)
        per_seed_sites.append(merged)
        point.append((float(np.mean(seed_point_i)) - float(np.mean(seed_point_a))) / float(np.mean(seed_point_i)))
    from eval.studyd import bootstrap_intervals

    seed_interval = bootstrap_intervals(point, seed=20261114)
    return {"point_mean_of_seed_ratios": seed_interval, "site_cluster": site_cluster_relative(per_seed_sites)}


def _side(item: dict) -> dict:
    from scipy.special import expit

    source = item["source"]
    comparable = item["comparable"][source]
    rows = source[comparable]
    y = item["ecoff_y"][rows].astype(int)
    if len(np.unique(y)) < 2:
        return {"status": "source_one_class"}
    fit_rows, cal_rows = train_test_split(np.arange(len(rows)), test_size=0.2, random_state=20261114, stratify=y)
    beta, intercept = fit_logistic(item["X"][rows[fit_rows]], y[fit_rows], C=1.0, l1_ratio=0.5, max_iter=200, seed=20261110)
    raw_cal = expit(intercept + item["X"][rows[cal_rows]] @ beta)
    temperature, bias = fit_bcts(raw_cal, y[cal_rows])
    target = item["target_rows"]
    raw_target = expit(intercept + item["X"][target] @ beta)
    calibrated = apply_bcts(raw_target, temperature, bias)
    source_pi = float(np.mean(y))
    pi_mlls = mlls_prior(calibrated, source_pi)
    mlls_p = shifted_binary(calibrated, source_pi, pi_mlls)
    predicted = (apply_bcts(raw_cal, temperature, bias) >= 0.5).astype(int)
    confusion = confusion_from_predictions(y[cal_rows], predicted)
    pi_bbse, bbse_status = bbse_prior(confusion, float(np.mean(calibrated >= 0.5)))
    eval_rows = target[item["comparable"][target]]
    y_eval = item["ecoff_y"][eval_rows].astype(int)
    raw_eval = expit(intercept + item["X"][eval_rows] @ beta)
    cal_eval = apply_bcts(raw_eval, temperature, bias)
    out = {
        "source_prevalence": source_pi,
        "true_target_prevalence": float(np.mean(y_eval)) if len(y_eval) else None,
        "mlls_prevalence": pi_mlls,
        "bbse_prevalence": pi_bbse,
        "bbse_status": bbse_status,
        "brier_identity": binary_brier(y_eval, raw_eval),
        "brier_bcts_only": binary_brier(y_eval, cal_eval),
        "brier_mlls": binary_brier(y_eval, shifted_binary(cal_eval, source_pi, pi_mlls)),
    }
    if np.isfinite(pi_bbse):
        out["brier_bbse"] = binary_brier(y_eval, shifted_binary(cal_eval, source_pi, pi_bbse))
    return out


def _public(record: dict) -> dict:
    kept = {"target": record["target"], "k": record["k"], "seed": record["seed"], "status": record["status"]}
    if record.get("status") != "ok":
        return kept
    kept["n_eval"] = record["n_eval"]
    for arm, payload in record.items():
        if not isinstance(payload, dict):
            continue
        kept[arm] = {key: value for key, value in payload.items() if key not in {"scores", "site_source", "site_rows"}}
    return kept


def main() -> None:
    plan = _plan()
    mode = sys.argv[1] if len(sys.argv) > 1 else "audit"
    OUT.mkdir(parents=True, exist_ok=True)
    phenotypes = read_table(assert_development_path(RAW / "cryptic" / "UKMYC_PHENOTYPES.parquet"))
    plates = read_table(assert_development_path(RAW / "cryptic" / "UKMYC_PLATES.parquet"))
    genomes = read_table(assert_development_path(RAW / "cryptic" / "GENOMES.parquet"))
    wgs = read_table(assert_development_path(RAW / "cryptic" / "WGS_SAMPLES.parquet"))
    layout_path = assert_development_path(RAW / "cryptic" / "PLATE_LAYOUT.parquet")
    assert_table_allowed(layout_path)
    layout = pd.read_parquet(layout_path)
    if mode == "audit":
        payload = {"label": "STUDY_E", "sealed_files_opened": False, "stamps": now_stamps(), "drugs": {}}
        for drug in DRUGS:
            wells = _wells(layout, drug)
            _cohort, counts = build_cohort(drug, float(plan["ecoff_mg_l"][drug]), phenotypes, plates, genomes, wgs)
            payload["drugs"][drug] = {"wells": wells, "counts": counts}
            print("audit", drug, counts.get("rows"), flush=True)
        (OUT / "mic_audit.json").write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        return
    drug = sys.argv[2] if len(sys.argv) > 2 else "EMB"
    if drug not in DRUGS:
        raise SystemExit("Refusing: Study E drugs are EMB, MXF and LEV.")
    wells = _wells(layout, drug)
    cohort, counts = build_cohort(drug, float(plan["ecoff_mg_l"][drug]), phenotypes, plates, genomes, wgs)
    items = _prepare_drug(plan, drug, cohort, wells["points"])
    selection_records = []
    for item in items:
        if item["target"] in plan["targets"]["selection"]:
            selection_records.extend(_score_item(item, plan))
    arms = [
        "ordinal_source",
        "ordinal_shift",
        "ordinal_l2sp",
        "mode_signature",
        "gaussian_interval",
        "gaussian_shift",
        "binary_frozen_head",
    ]
    selection_table = _summarise(selection_records, plan["targets"]["selection"], arms, int(plan["primary_k"]))
    ranked = sorted(
        (name for name in plan["models"]["eligible_to_win"] if name in selection_table),
        key=lambda name: (selection_table[name]["mean"], name if name != plan["models"]["tie_break"] else ""),
    )
    winner = ranked[0] if ranked else None
    confirmation_records = []
    descriptive_records = []
    for item in items:
        if item["target"] in plan["targets"]["confirmation"]:
            confirmation_records.extend(_score_item(item, plan))
        elif item["target"] in plan["targets"]["descriptive"]:
            descriptive_records.extend(_score_item(item, plan))
    confirmation_table = _summarise(confirmation_records, plan["targets"]["confirmation"], arms, int(plan["primary_k"]))
    relative = _relative(confirmation_records, plan["targets"]["confirmation"], winner, int(plan["primary_k"])) if winner else None
    cleared = False
    if relative and relative["site_cluster"]["ci95"][0] is not None:
        cleared = bool(relative["site_cluster"]["mean"] >= 0.05 and relative["site_cluster"]["ci95"][0] > 0.05)
    source_rps = confirmation_table.get("ordinal_source", {}).get("mean")
    winner_rps = confirmation_table.get(winner, {}).get("mean") if winner else None
    absolute = None
    if source_rps is not None and winner_rps is not None:
        absolute = {
            "source_rps": source_rps,
            "winner_rps": winner_rps,
            "absolute_reduction": source_rps - winner_rps,
            "absolute_margin": 0.05 * source_rps,
        }
    lineage_means = []
    pooled = selection_records + confirmation_records
    if winner:
        for target in ("L2", "L3", "L4"):
            ratios = []
            for seed in range(1, 21):
                row = next(item for item in pooled if item["target"] == target and item["k"] == int(plan["primary_k"]) and item["seed"] == seed)
                base = float(row["ordinal_source"]["rps"])
                ratios.append((base - float(row[winner]["rps"])) / base)
            lineage_means.append(float(np.mean(ratios)))
    descriptive_lineages = lineage_cluster_relative(lineage_means) if lineage_means else None
    side = {item["target"]: _side(item) for item in items if item["target"] in ("L2", "L3", "L4")}
    by_k = {}
    all_records = selection_records + confirmation_records + descriptive_records
    for k in plan["k"]:
        by_k[str(k)] = {
            "selection": _summarise(selection_records, plan["targets"]["selection"], arms, int(k)),
            "confirmation": _summarise(confirmation_records, plan["targets"]["confirmation"], arms, int(k)),
            "descriptive_L1": _summarise(descriptive_records, ["L1"], arms, int(k)),
        }
    payload = {
        "label": "STUDY_E",
        "drug": drug,
        "sealed_files_opened": False,
        "stamps": now_stamps(),
        "wells": wells,
        "cohort": counts,
        "winner": winner,
        "confirmation_relative_reduction": relative,
        "absolute_margin": absolute,
        "descriptive_three_lineage": descriptive_lineages,
        "clears_margin": cleared,
        "selection_k50": selection_table,
        "confirmation_k50": confirmation_table,
        "by_k": by_k,
        "side_arm": side,
        "tau": {item["target"]: item["tau"] for item in items},
    }
    (OUT / f"{drug}.json").write_text(json.dumps(payload, indent=2, sort_keys=True, default=str) + "\n", encoding="utf-8")
    (OUT / f"{drug}_draws.json").write_text(
        json.dumps([_public(record) for record in all_records], indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    print("winner", drug, winner, "clears", cleared, flush=True)


if __name__ == "__main__":
    main()
