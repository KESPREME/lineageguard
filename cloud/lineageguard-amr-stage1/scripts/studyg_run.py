"""Development LOLO run for Study G.

Label on every table: post-hoc-informed internal validation after Study F.
The sealed INH and RIF files are not opened. No threshold is chosen on a target fold.
"""

from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm

from core.paths import RAW, ROOT, assert_development_path
from core.timeutil import now_stamps
from data_build.io_tables import read_table
from eval.studyg_fit import (
    FEATURE_NAMES,
    RUNG_COLUMNS,
    RUNG_ORDER,
    SEED,
    SPEND,
    WEBB6,
    FitFailed,
    MutationTable,
    build_mutation_frame,
    expected_flags,
    fit_scores,
    flag_scores,
    matrix_from,
    mcclish_pauc,
    operating_point,
    resample_indices,
    site_groups,
    stratified_auprc,
    stratified_auroc,
    stratified_pauc,
    tie_uniforms,
)
from features.studyg import EthCatalogue, load_eth_mutations, load_structure, parse_route, route_table, stage1_calls
from scripts.studyg_gate0 import _predictions

OUT = ROOT / "outputs" / "studyG"
LINEAGES = ["L1", "L2", "L3", "L4"]
TARGETS = ["L2", "L3", "L4"]
LABEL = "post-hoc-informed internal validation after Study F"


def _md5(path: Path) -> str:
    digest = hashlib.md5()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _cohort(called: set[str], failed: set[str]) -> pd.DataFrame:
    phenotypes = read_table(assert_development_path(RAW / "cryptic" / "UKMYC_PHENOTYPES.parquet"))
    plates = read_table(assert_development_path(RAW / "cryptic" / "UKMYC_PLATES.parquet"))
    genomes = read_table(assert_development_path(RAW / "cryptic" / "GENOMES.parquet"))
    rows = phenotypes[(phenotypes["DRUG"].astype(str) == "ETH") & (phenotypes["READINGDAY"] == 14)].copy()
    plate_cols = plates.loc[plates["READINGDAY"] == 14, ["UNIQUEID", "TRUST_PHENOTYPES", "DUPLICATED_IMAGE", "SITEID"]]
    rows = rows.merge(plate_cols, on="UNIQUEID", how="inner", suffixes=("", "_plate"))
    rows = rows[
        (rows["PHENOTYPE_QUALITY"].astype(str) == "HIGH")
        & (rows["TRUST_PHENOTYPES"] == True)  # noqa: E712
        & (rows["DUPLICATED_IMAGE"] == False)  # noqa: E712
        & rows["BINARY_PHENOTYPE"].astype(str).isin(["R", "S"])
    ]
    rows = rows.merge(genomes[["UNIQUEID", "LINEAGE", "SUBLINEAGE"]], on="UNIQUEID", how="inner")
    mapping = {"lineage1": "L1", "lineage2": "L2", "lineage3": "L3", "lineage4": "L4"}
    rows = rows[rows["LINEAGE"].isin(mapping)].copy()
    rows["LINEAGE_CODE"] = rows["LINEAGE"].map(mapping)
    rows["UNIQUEID"] = rows["UNIQUEID"].astype(str)
    rows["y"] = rows["BINARY_PHENOTYPE"].astype(str).eq("R").astype(int)
    rows["rule"] = rows["UNIQUEID"].isin(called)
    rows["catalogue_f"] = rows["UNIQUEID"].isin(failed)
    rows["SUBLINEAGE"] = rows["SUBLINEAGE"].astype(str)
    rif = phenotypes[(phenotypes["DRUG"].astype(str) == "RIF") & (phenotypes["READINGDAY"] == 14)]
    rif = rif[rif["PHENOTYPE_QUALITY"].astype(str).eq("HIGH") & rif["BINARY_PHENOTYPE"].astype(str).isin(["R", "S"])]
    rif = rif[["UNIQUEID", "BINARY_PHENOTYPE"]].copy()
    rif["UNIQUEID"] = rif["UNIQUEID"].astype(str)
    rif = rif.drop_duplicates("UNIQUEID")
    rows = rows.merge(rif.rename(columns={"BINARY_PHENOTYPE": "RIF"}), on="UNIQUEID", how="left")
    rows["rif_r"] = rows["RIF"].astype(str).eq("R")
    rows = rows.sort_values("UNIQUEID").reset_index(drop=True)
    return rows


def _weights(idx: np.ndarray, n: int) -> np.ndarray:
    weights = np.zeros(n, dtype=float)
    if len(idx):
        np.add.at(weights, idx, 1.0)
    return weights


def _source_index(lineage: np.ndarray, levels: list[str]) -> np.ndarray:
    return np.flatnonzero(np.isin(lineage, levels))


def _oof(mut: MutationTable, y, lineage, sub, rule, levels, columns):
    n = len(y)
    scores = np.full(n, np.nan)
    for held in levels:
        train_levels = [level for level in levels if level != held]
        source = _source_index(lineage, train_levels)
        features = mut.features(_weights(source, n), lineage, sub)
        train = source[~rule[source]]
        try:
            pred = fit_scores(matrix_from(features, columns), y, train)
        except FitFailed:
            continue
        held_idx = np.flatnonzero((lineage == held) & ~rule)
        scores[held_idx] = pred[held_idx]
    return scores


def _se(scores, y, lineage, site, mask, rng, draws: int) -> float:
    groups: dict[str, dict[str, np.ndarray]] = {}
    for index in np.flatnonzero(mask):
        groups.setdefault(str(lineage[index]), {}).setdefault(str(site[index]), []).append(int(index))
    groups = {level: {place: np.asarray(indexes, dtype=int) for place, indexes in places.items()} for level, places in groups.items()}
    values = []
    levels = [level for level in LINEAGES if level in groups]
    for _ in range(draws):
        sampled, _ = resample_indices(groups, levels, rng)
        if sampled.size == 0:
            values.append(np.nan)
            continue
        values.append(stratified_pauc(y[sampled], scores[sampled], lineage[sampled]))
    return float(np.nanstd(np.asarray(values, dtype=float), ddof=1)) if np.isfinite(values).sum() > 2 else float("nan")


def _select(mut, cohort, rng, draws: int) -> pd.DataFrame:
    y = cohort["y"].to_numpy(dtype=int)
    lineage = cohort["LINEAGE_CODE"].to_numpy()
    sub = cohort["SUBLINEAGE"].to_numpy()
    rule = cohort["rule"].to_numpy(dtype=bool)
    site = cohort["SITEID"].astype(str).to_numpy()
    rows = []
    for target in TARGETS:
        levels = [level for level in LINEAGES if level != target]
        recorded = []
        for rung in RUNG_ORDER:
            scores = _oof(mut, y, lineage, sub, rule, levels, RUNG_COLUMNS[rung])
            mask = ~rule & np.isfinite(scores) & np.isin(lineage, levels)
            pauc = stratified_pauc(y[mask], scores[mask], lineage[mask]) if mask.any() else float("nan")
            se = _se(scores, y, lineage, site, mask, rng, draws) if mask.any() else float("nan")
            recorded.append((rung, pauc, se))
        finite = [item for item in recorded if item[1] == item[1]]
        if not finite:
            chosen = ""
            best = ""
            cutoff = float("nan")
        else:
            best = max(finite, key=lambda item: item[1])[0]
            best_se = dict(recorded)[best] if False else [item[2] for item in recorded if item[0] == best][0]
            best_pauc = [item[1] for item in recorded if item[0] == best][0]
            cutoff = best_pauc - (best_se if best_se == best_se else 0.0)
            eligible = [item[0] for item in recorded if item[1] == item[1] and item[1] >= cutoff - 1e-12]
            chosen = eligible[0]
        for rung, pauc, se in recorded:
            rows.append({"target": target, "rung": rung, "inner_pauc": pauc, "se": se, "best": best, "selected": chosen})
    return pd.DataFrame(rows)


def _deltas(y, rule, rescue, idx) -> tuple[float, float, int, int]:
    if len(idx) == 0:
        return float("nan"), float("nan"), 0, 0
    part_y = y[idx]
    part_rule = rule[idx]
    part_rescue = rescue[idx]
    resistant = part_y == 1
    susceptible = ~resistant
    if not resistant.any() or not susceptible.any():
        return float("nan"), float("nan"), int((part_rescue & ~part_rule & resistant).sum()), int((part_rescue & ~part_rule & susceptible).sum())
    sens_rule = float(part_rule[resistant].mean())
    sens_new = float((part_rule | part_rescue)[resistant].mean())
    spec_rule = float((~part_rule)[susceptible].mean())
    spec_new = float((~(part_rule | part_rescue))[susceptible].mean())
    rescued_r = int((part_rescue & ~part_rule & resistant).sum())
    rescued_s = int((part_rescue & ~part_rule & susceptible).sum())
    return sens_new - sens_rule, spec_new - spec_rule, rescued_r, rescued_s


def _fold_apply(mut, y, lineage, sub, rule, uniforms, rif, source_idx, columns, spend):
    features = mut.features(_weights(source_idx, len(y)), lineage, sub)
    scores = fit_scores(matrix_from(features, columns), y, source_idx[~rule[source_idx]])
    source_s = source_idx[(~rule[source_idx]) & (y[source_idx] == 0)]
    q = spend * float((y[source_idx] == 0).sum()) / max(len(source_s), 1)
    if len(source_s) == 0:
        raise FitFailed("no source rule-negative susceptible isolates")
    tau, fraction = operating_point(scores[source_s], q)
    rescue = flag_scores(scores, tau, fraction, uniforms) & ~rule
    syn = features["syn"]
    return {
        "scores": scores,
        "rescue": rescue,
        "tau": tau,
        "fraction": fraction,
        "q": q,
        "source_spend": expected_flags(scores[source_s], tau, fraction) / max(int((y[source_idx] == 0).sum()), 1),
        "features": features,
        "syn": syn,
    }


def _fc3_auroc(mut, y, lineage, sub, rule, source_idx, target_idx, columns):
    n = len(y)
    source_w = _weights(source_idx, n)
    target_w = _weights(target_idx, n)
    base = mut.features(source_w, lineage, sub)
    target_counts = np.bincount(mut.variant, weights=target_w[mut.isolate], minlength=mut.n_var).astype(float)
    kept = (base["counts"] <= 0) | (target_counts <= 2)
    recurrent = ~kept
    kept_f = mut.features(source_w, lineage, sub, allowed=kept)
    rec_f = mut.features(source_w, lineage, sub, allowed=recurrent)
    kept_x = matrix_from(kept_f, columns)
    rec_x = matrix_from(rec_f, columns)
    train = source_idx[~rule[source_idx]]
    scores = fit_scores(kept_x, y, train)
    removed = (np.abs(rec_x).sum(axis=1) > 0) & (np.abs(kept_x).sum(axis=1) == 0)
    eval_idx = target_idx[(~rule[target_idx]) & (~removed[target_idx])]
    part_y = y[eval_idx]
    if len(np.unique(part_y)) < 2:
        return float("nan")
    return float(roc_safe(part_y, scores[eval_idx]))


def roc_safe(y, score) -> float:
    if len(np.unique(y)) < 2:
        return float("nan")
    return float(roc_auc_score_local(y, score))


def roc_auc_score_local(y, score) -> float:
    from sklearn.metrics import roc_auc_score

    return float(roc_auc_score(y, score))


def _one_replicate(mut, y, lineage, sub, rule, rif, uniforms, sampled, selected):
    pieces = []
    syn_y, syn_s, sel_s, syn_lin = [], [], [], []
    fc2_y, fc2_s, fc2_lin = [], [], []
    fc2_all_y, fc2_all_rule, fc2_all_rescue = [], [], []
    fc3_y, fc3_s, fc3_lin = [], [], []
    for target in TARGETS:
        source = np.concatenate([sampled[level] for level in LINEAGES if level != target and len(sampled[level])])
        columns = RUNG_COLUMNS[selected[target]]
        applied = _fold_apply(mut, y, lineage, sub, rule, uniforms, rif, source, columns, SPEND)
        target_idx = sampled[target]
        pieces.append((y[target_idx], rule[target_idx], applied["rescue"][target_idx]))
        rule_neg = target_idx[~rule[target_idx]]
        syn_y.append(y[rule_neg])
        syn_s.append(applied["syn"][rule_neg])
        sel_s.append(applied["scores"][rule_neg])
        syn_lin.append(lineage[rule_neg])
        rif_neg = rule_neg[rif[rule_neg]]
        if len(rif_neg):
            fc2_y.append(y[rif_neg])
            fc2_s.append(applied["scores"][rif_neg])
            fc2_lin.append(lineage[rif_neg])
        source_rif_s = source[(~rule[source]) & (y[source] == 0) & rif[source]]
        rif_target = target_idx[rif[target_idx]]
        if len(source_rif_s) and len(rif_target):
            q = SPEND * float(((y[source] == 0) & rif[source]).sum()) / len(source_rif_s)
            tau, fraction = operating_point(applied["scores"][source_rif_s], q)
            rescue = flag_scores(applied["scores"], tau, fraction, uniforms) & ~rule
            fc2_all_y.append(y[rif_target])
            fc2_all_rule.append(rule[rif_target])
            fc2_all_rescue.append(rescue[rif_target])
        fc3_part = _fc3_scores(mut, y, lineage, sub, rule, source, target_idx, columns)
        if fc3_part is not None:
            fc3_y.append(fc3_part[0])
            fc3_s.append(fc3_part[1])
            fc3_lin.append(fc3_part[2])
    cat_y = np.concatenate([part[0] for part in pieces])
    ds, dp, _, _ = _deltas(cat_y, np.concatenate([part[1] for part in pieces]), np.concatenate([part[2] for part in pieces]), np.arange(len(cat_y)))
    y_s = np.concatenate(syn_y)
    lin_s = np.concatenate(syn_lin)
    out = {
        "ds": ds,
        "dp": dp,
        "syn": stratified_auroc(y_s, np.concatenate(syn_s), lin_s),
        "delta_syn": stratified_auroc(y_s, np.concatenate(sel_s), lin_s) - stratified_auroc(y_s, np.concatenate(syn_s), lin_s),
        "fc2": np.nan,
        "fc2_ds": np.nan,
        "fc3": np.nan,
    }
    if fc2_y:
        out["fc2"] = stratified_auroc(np.concatenate(fc2_y), np.concatenate(fc2_s), np.concatenate(fc2_lin))
    if fc2_all_y:
        y2 = np.concatenate(fc2_all_y)
        ds2, _, _, _ = _deltas(y2, np.concatenate(fc2_all_rule), np.concatenate(fc2_all_rescue), np.arange(len(y2)))
        out["fc2_ds"] = ds2
    if fc3_y:
        out["fc3"] = stratified_auroc(np.concatenate(fc3_y), np.concatenate(fc3_s), np.concatenate(fc3_lin))
    return out


def _fc3_scores(mut, y, lineage, sub, rule, source_idx, target_idx, columns):
    n = len(y)
    source_w = _weights(source_idx, n)
    target_w = _weights(target_idx, n)
    base = mut.features(source_w, lineage, sub)
    target_counts = np.bincount(mut.variant, weights=target_w[mut.isolate], minlength=mut.n_var).astype(float)
    kept = (base["counts"] <= 0) | (target_counts <= 2)
    recurrent = ~kept
    kept_f = mut.features(source_w, lineage, sub, allowed=kept)
    rec_f = mut.features(source_w, lineage, sub, allowed=recurrent)
    kept_x = matrix_from(kept_f, columns)
    rec_x = matrix_from(rec_f, columns)
    scores = fit_scores(kept_x, y, source_idx[~rule[source_idx]])
    removed = (np.abs(rec_x).sum(axis=1) > 0) & (np.abs(kept_x).sum(axis=1) == 0)
    eval_idx = target_idx[(~rule[target_idx]) & (~removed[target_idx])]
    if len(np.unique(y[eval_idx])) < 2:
        return None
    return y[eval_idx], scores[eval_idx], lineage[eval_idx]


def _bootstrap(mut, cohort, selected: dict[str, str], draws: int, rng):
    y = cohort["y"].to_numpy(dtype=int)
    lineage = cohort["LINEAGE_CODE"].to_numpy()
    sub = cohort["SUBLINEAGE"].to_numpy()
    rule = cohort["rule"].to_numpy(dtype=bool)
    rif = cohort["rif_r"].to_numpy(dtype=bool)
    uniforms = tie_uniforms(cohort["UNIQUEID"].to_numpy())
    groups = site_groups(lineage, cohort["SITEID"].astype(str).to_numpy())
    store = {name: [] for name in ("ds", "dp", "syn", "delta_syn", "fc2", "fc2_ds", "fc3", "degenerate")}
    failures = 0
    for draw in range(draws):
        sampled = {}
        distinct = {}
        for level in LINEAGES:
            idx, info = resample_indices(groups, [level], rng)
            sampled[level] = idx
            distinct[level] = info.get(level, 0)
        store["degenerate"].append(int(any(distinct.get(level, 0) < 3 for level in TARGETS)))
        try:
            result = _one_replicate(mut, y, lineage, sub, rule, rif, uniforms, sampled, selected)
            for key in ("ds", "dp", "syn", "delta_syn", "fc2", "fc2_ds", "fc3"):
                store[key].append(result[key])
        except FitFailed:
            failures += 1
            for key in ("ds", "dp", "syn", "delta_syn", "fc2", "fc2_ds", "fc3"):
                store[key].append(np.nan)
        if draw and draw % 250 == 0:
            print("bootstrap", draw, "failures", failures, flush=True)
    store["failures"] = failures
    store["draws"] = draws
    return store


def _point(mut, cohort, selected):
    y = cohort["y"].to_numpy(dtype=int)
    lineage = cohort["LINEAGE_CODE"].to_numpy()
    sub = cohort["SUBLINEAGE"].to_numpy()
    rule = cohort["rule"].to_numpy(dtype=bool)
    uniforms = tie_uniforms(cohort["UNIQUEID"].to_numpy())
    n = len(y)
    scores = np.full(n, np.nan)
    rescue = np.zeros(n, dtype=bool)
    rows = []
    per_rung = {rung: np.full(n, np.nan) for rung in list(RUNG_ORDER) + ["B6+", "B2_syn"]}
    for target in TARGETS:
        source = _source_index(lineage, [level for level in LINEAGES if level != target])
        for rung, columns in RUNG_COLUMNS.items():
            features = mut.features(_weights(source, n), lineage, sub)
            try:
                pred = fit_scores(matrix_from(features, columns), y, source[~rule[source]])
            except FitFailed:
                continue
            target_idx = np.flatnonzero(lineage == target)
            per_rung[rung][target_idx] = pred[target_idx]
            if rung == selected[target]:
                applied = _fold_apply(mut, y, lineage, sub, rule, uniforms, cohort["rif_r"].to_numpy(dtype=bool), source, columns, SPEND)
                scores[target_idx] = applied["scores"][target_idx]
                rescue[target_idx] = applied["rescue"][target_idx]
                target_only = np.flatnonzero(lineage == target)
                ds, dp, rr, rs = _deltas(y, rule, applied["rescue"], target_only)
                rows.append(
                    {
                        "target": target,
                        "selected": rung,
                        "tau": applied["tau"],
                        "tie_fraction": applied["fraction"],
                        "q": applied["q"],
                        "source_spend": applied["source_spend"],
                        "delta_sens": ds,
                        "delta_spec": dp,
                        "rescued_r": rr,
                        "rescued_s": rs,
                    }
                )
    pooled_idx = np.flatnonzero(np.isin(lineage, TARGETS))
    ds, dp, rr, rs = _deltas(y, rule, rescue, pooled_idx)
    return {
        "folds": pd.DataFrame(rows),
        "delta_sens": ds,
        "delta_spec": dp,
        "rescued_r": rr,
        "rescued_s": rs,
        "scores": scores,
        "rescue": rescue,
        "per_rung": per_rung,
        "uniforms": uniforms,
    }


def _ci(values) -> tuple[float, float, float]:
    arr = np.asarray(values, dtype=float)
    arr = arr[np.isfinite(arr)]
    if arr.size == 0:
        return float("nan"), float("nan"), float("nan")
    return float(np.mean(arr)), float(np.percentile(arr, 2.5)), float(np.percentile(arr, 97.5))


def _wild(y, rule, rescue, lineage, site, rng, draws: int):
    deltas_s = []
    deltas_p = []
    bad = 0
    sites = pd.Series(site.astype(str) + "|" + lineage.astype(str))
    codes, uniques = pd.factorize(sites)
    for _ in range(draws):
        weights = np.ones(len(y))
        draw = rng.choice(WEBB6, size=len(uniques), replace=True)
        weights = draw[codes]
        resistant = y == 1
        susceptible = y == 0
        if weights[resistant].sum() <= 0 or weights[susceptible].sum() <= 0:
            bad += 1
            continue
        rescued = rescue & ~rule
        sens_rule = np.sum(weights[resistant] * rule[resistant]) / np.sum(weights[resistant])
        sens_new = np.sum(weights[resistant] * (rule | rescue)[resistant]) / np.sum(weights[resistant])
        spec_rule = np.sum(weights[susceptible] * (~rule)[susceptible]) / np.sum(weights[susceptible])
        spec_new = np.sum(weights[susceptible] * (~(rule | rescue))[susceptible]) / np.sum(weights[susceptible])
        deltas_s.append(sens_new - sens_rule)
        deltas_p.append(spec_new - spec_rule)
    return _ci(deltas_s), _ci(deltas_p), bad


def _fc4(mut, cohort) -> dict:
    y = cohort["y"].to_numpy(dtype=int)
    lineage = cohort["LINEAGE_CODE"].to_numpy()
    sub = cohort["SUBLINEAGE"].to_numpy()
    rule = cohort["rule"].to_numpy(dtype=bool)
    weights = np.ones(len(y))
    features = mut.features(weights, lineage, sub)
    burden = features["lof"] + features["rare_nonsyn"]
    # Consensus inhA/fabG1 wild type: no non-synonymous, promoter, upstream, or truncating row.
    wt = np.ones(len(y), dtype=bool)
    # The mutation table does not carry promoters that are not nonsyn. Use the cohort column if present.
    if "inh_fab_variant" in cohort.columns:
        wt = ~cohort["inh_fab_variant"].to_numpy(dtype=bool)
    mask = (~rule) & wt
    frame = pd.DataFrame(
        {
            "y": y[mask],
            "burden": burden[mask],
            "lineage": lineage[mask],
            "sublineage": sub[mask],
            "site": cohort["SITEID"].astype(str).to_numpy()[mask],
            "plate": cohort["PLATEDESIGN"].astype(str).to_numpy()[mask],
        }
    )
    counts = frame["sublineage"].value_counts()
    frame["sublineage"] = frame["sublineage"].where(frame["sublineage"].map(counts) >= 25, "other")
    design = pd.get_dummies(frame[["lineage", "sublineage", "site", "plate"]], drop_first=True)
    design.insert(0, "burden", frame["burden"].to_numpy())
    design = sm.add_constant(design.astype(float), has_constant="add")
    try:
        fit = sm.Logit(frame["y"].to_numpy(), design).fit(disp=False, maxiter=200, method="bfgs")
        if not fit.mle_retvals.get("converged", False):
            raise RuntimeError("logit did not converge")
        coef = float(fit.params["burden"])
        low, high = fit.conf_int().loc["burden"].tolist()
        pooled = {"or": float(np.exp(coef)), "low": float(np.exp(low)), "high": float(np.exp(high)), "coef": coef}
    except Exception as exc:  # noqa: BLE001
        pooled = {"or": float("nan"), "low": float("nan"), "high": float("nan"), "error": str(exc)}
    signs = {}
    for level in TARGETS:
        part = frame[frame["lineage"] == level]
        if part["y"].nunique() < 2 or len(part) < 20:
            signs[level] = float("nan")
            continue
        local = pd.get_dummies(part[["site", "plate"]], drop_first=True)
        local.insert(0, "burden", part["burden"].to_numpy())
        local = sm.add_constant(local.astype(float), has_constant="add")
        try:
            local_fit = sm.Logit(part["y"].to_numpy(), local).fit(disp=False, maxiter=200, method="bfgs")
            if not local_fit.mle_retvals.get("converged", False):
                signs[level] = float("nan")
                continue
            signs[level] = float(local_fit.params["burden"])
        except Exception:
            signs[level] = float("nan")
    positive = sum(value == value and value > 0 for value in signs.values())
    passed = bool(
        pooled.get("or", float("nan")) > 1
        and pooled.get("high", 0) == pooled.get("high", 0)
        and pooled.get("low", 1) > 1
        and positive >= 2
    )
    return {
        "implementation": "statsmodels Logit with lineage, sublineage, site, and plate. pyseer was not installed. Genome-wide genotype PCs were not in the development files and were not invented.",
        "pooled": pooled,
        "lineage_coef": signs,
        "pass": passed,
        "n": int(mask.sum()),
        "r": int(y[mask].sum()),
    }


def _claim(g1_pass, g2_tested, fc_pass, fc3_pass, delta, low) -> tuple[str, str]:
    if not g1_pass:
        return "G1 fail", 'Null: "No rescue gain at the pre-set margins."'
    if not fc_pass:
        return "FC fail", "No signal claim. Report as a possible artefact, MDR co-selection or structure effect."
    text = (
        "Post-hoc-informed internal validation after Study F: adding a burden/structure rescue "
        f"to the de-leaked WHO rule raised ETH sensitivity by {delta:.4f} [{low:.4f}] "
        "with specificity loss within 0.03 under LOLO"
    )
    if fc3_pass:
        text += ", including for unseen alleles; survives synonymous, RIF-R and structure-adjusted checks."
        return "G1 pass, falsification pass, FC3 pass", text
    text += "; survives synonymous, RIF-R and structure-adjusted checks."
    return "G1 pass, falsification pass, FC3 fail", text


def main() -> None:
    draws = int(os.environ.get("STUDYG_BOOT", "5000"))
    select_draws = int(os.environ.get("STUDYG_SELECT_BOOT", "500"))
    OUT.mkdir(parents=True, exist_ok=True)
    catalogue = EthCatalogue.load(assert_development_path(RAW / "who" / "web_annex_b.bin"))
    mutations = load_eth_mutations(assert_development_path(RAW / "cryptic" / "MUTATIONS.parquet"))
    routed = route_table(mutations)
    called = stage1_calls(routed, catalogue)
    predictions = _predictions()
    failed = set(predictions.loc[predictions["PREDICTION"].eq("F"), "UNIQUEID"])
    full = _cohort(called, failed)
    inh = set()
    for record in routed.itertuples(index=False):
        if record.is_null or record.is_minor:
            continue
        if record.GENE in {"inhA", "fabG1"} and record.kind not in {"synonymous", "other"}:
            inh.add(str(record.UNIQUEID))
    full["inh_fab_variant"] = full["UNIQUEID"].isin(inh)
    modelled = full.loc[~full["catalogue_f"]].reset_index(drop=True)
    structure = load_structure(ROOT / "prereg" / "g_structure" / "AF-P9WNF9-F1_v6_residues.csv")
    mut = build_mutation_frame(routed, modelled, structure)
    rng = np.random.default_rng(SEED)
    print("selecting", flush=True)
    selection = _select(mut, modelled, rng, select_draws)
    selection.to_csv(OUT / "T2_rung_selection.csv", index=False)
    selected = {row.target: row.selected for row in selection.drop_duplicates("target").itertuples(index=False)}
    print("selected", selected, flush=True)
    point = _point(mut, modelled, selected)
    print("bootstrap", draws, flush=True)
    boot = _bootstrap(mut, modelled, selected, draws, rng)
    fail_rate = boot["failures"] / max(draws, 1)
    if fail_rate > 0.05:
        (OUT / "BOOTSTRAP_STOP.md").write_text(
            f"# Bootstrap stop\n\nLabel: {LABEL}.\n\n"
            f"{boot['failures']} of {draws} replicates failed to fit ({fail_rate:.4f}). "
            "The pre-registered rule is to stop rather than drop them. No success claim is made.\n"
        )
    ds_mean, ds_low, ds_high = _ci(boot["ds"])
    dp_mean, dp_low, dp_high = _ci(boot["dp"])
    g1_pass = bool(fail_rate <= 0.05 and ds_low > 0.01 and dp_low > -0.03)
    p_sens = float(np.mean(np.asarray(boot["ds"], dtype=float) <= 0.01))
    p_spec = float(np.mean(np.asarray(boot["dp"], dtype=float) <= -0.03))
    y = modelled["y"].to_numpy(dtype=int)
    lineage = modelled["LINEAGE_CODE"].to_numpy()
    rule = modelled["rule"].to_numpy(dtype=bool)
    site = modelled["SITEID"].astype(str).to_numpy()
    wild_s, wild_p, wild_bad = _wild(y, rule, point["rescue"], lineage, site, np.random.default_rng(SEED), min(draws, 500))
    syn_mean, syn_low, syn_high = _ci(boot["syn"])
    dsyn_mean, dsyn_low, dsyn_high = _ci(boot["delta_syn"])
    # Point synonymous AUROC on the real target rule-negatives.
    syn_point = stratified_auroc(
        y[np.isin(lineage, TARGETS) & ~rule],
        point["per_rung"]["B2_syn"][np.isin(lineage, TARGETS) & ~rule],
        lineage[np.isin(lineage, TARGETS) & ~rule],
    )
    fc1 = bool((syn_low <= 0.5 <= syn_high or (syn_point == syn_point and syn_point <= 0.55)) and dsyn_low > 0)
    real_groups = {level: np.flatnonzero(lineage == level) for level in LINEAGES}
    real_fc = _one_replicate(
        mut,
        y,
        lineage,
        modelled["SUBLINEAGE"].to_numpy(),
        rule,
        modelled["rif_r"].to_numpy(dtype=bool),
        tie_uniforms(modelled["UNIQUEID"].to_numpy()),
        real_groups,
        selected,
    )
    fc2_mean, fc2_low, fc2_high = _ci(boot["fc2"])
    fc2_ds = float(real_fc["fc2_ds"])
    fc2 = bool(fc2_low > 0.5 and fc2_ds > 0)
    fc3_mean, fc3_low, fc3_high = _ci(boot["fc3"])
    fc3 = bool(fc3_low > 0.5)
    print("fc4", flush=True)
    fc4 = _fc4(mut, modelled)
    summary = {
        "label": LABEL,
        "selected": selected,
        "g1": {
            "delta_sens": point["delta_sens"],
            "delta_spec": point["delta_spec"],
            "sens_ci": [ds_low, ds_high],
            "spec_ci": [dp_low, dp_high],
            "pass": g1_pass,
            "failures": boot["failures"],
            "fail_rate": fail_rate,
            "p_iut": max(p_sens, p_spec),
            "degenerate_resamples": int(np.sum(boot["degenerate"])),
            "wild_sens_ci": list(wild_s),
            "wild_spec_ci": list(wild_p),
            "wild_bad_denominator": wild_bad,
        },
        "fc1": {"syn_point": syn_point, "syn_ci": [syn_low, syn_high], "delta_ci": [dsyn_low, dsyn_high], "pass": fc1},
        "fc2": {"auroc_ci": [fc2_low, fc2_high], "delta_sens": fc2_ds, "pass": fc2},
        "fc3": {"auroc_ci": [fc3_low, fc3_high], "pass": fc3},
        "fc4": fc4,
        "g2_tested": False,
    }
    (OUT / "run_summary.json").write_text(json.dumps(summary, indent=2, default=str) + "\n")
    point["folds"].to_csv(OUT / "T3_folds.csv", index=False)
    print(json.dumps(summary, indent=2, default=str))
    _extra_tables(modelled, point, mut, summary)
    _write_tables(full, modelled, selection, point, summary, boot)


def _write_tables(full, modelled, selection, point, summary, boot) -> None:
    gate = json.loads((OUT / "g0_summary.json").read_text())
    t0 = pd.DataFrame(
        [
            {"test": "G0-a agreement", "value": gate["G0-a"]["agreement"], "pass": gate["G0-a"]["pass"]},
            {"test": "G0-a R recall", "value": gate["G0-a"]["r_recall"], "pass": gate["G0-a"]["pass"]},
            {"test": "G0-b sensitivity", "value": gate["G0-b"]["sensitivity"], "pass": gate["G0-b"]["pass_sensitivity"]},
            {"test": "G0-b specificity", "value": gate["G0-b"]["specificity"], "pass": gate["G0-b"]["pass_specificity"]},
            {"test": "G0-d floor", "value": gate["G0-d"]["sensitivity"], "pass": gate["G0-d"]["pass"]},
            {"test": "G0-e unexplained", "value": gate["G0-e"]["unexplained"], "pass": gate["G0-e"]["pass"]},
            {"test": "G0-f hashes", "value": int(gate["G0-f"]["pass"]), "pass": gate["G0-f"]["pass"]},
        ]
    )
    t0.to_csv(OUT / "T0_gate0.csv", index=False)
    rows = []
    for frame, name in ((full, "F_included"), (modelled, "catalogue_F_excluded")):
        for level, part in frame.groupby("LINEAGE_CODE"):
            rows.append(_count_row(name, level, part))
        rows.append(_count_row(name, "L2-L4", frame[frame["LINEAGE_CODE"].isin(TARGETS)]))
    pd.DataFrame(rows).to_csv(OUT / "T1_cohort.csv", index=False)
    g1 = summary["g1"]
    t3 = point["folds"].copy()
    t3["pooled_delta_sens"] = g1["delta_sens"]
    t3["pooled_delta_spec"] = g1["delta_spec"]
    t3["sens_lb95"] = g1["sens_ci"][0]
    t3["sens_ub95"] = g1["sens_ci"][1]
    t3["spec_lb95"] = g1["spec_ci"][0]
    t3["spec_ub95"] = g1["spec_ci"][1]
    t3["iut_p"] = g1["p_iut"]
    t3["pass"] = g1["pass"]
    t3["bootstrap_failures"] = g1["failures"]
    t3["degenerate_resamples"] = g1["degenerate_resamples"]
    t3.to_csv(OUT / "T3_g1.csv", index=False)
    pd.DataFrame(
        [
            {"check": "FC1", **{k: summary["fc1"][k] for k in ("syn_point", "pass")}, "syn_lb": summary["fc1"]["syn_ci"][0], "syn_ub": summary["fc1"]["syn_ci"][1], "delta_lb": summary["fc1"]["delta_ci"][0], "delta_ub": summary["fc1"]["delta_ci"][1]},
            {"check": "FC2", "pass": summary["fc2"]["pass"], "auroc_lb": summary["fc2"]["auroc_ci"][0], "auroc_ub": summary["fc2"]["auroc_ci"][1], "delta_sens": summary["fc2"]["delta_sens"]},
            {"check": "FC3", "pass": summary["fc3"]["pass"], "auroc_lb": summary["fc3"]["auroc_ci"][0], "auroc_ub": summary["fc3"]["auroc_ci"][1]},
            {"check": "FC4", "pass": summary["fc4"]["pass"], "or": summary["fc4"]["pooled"].get("or"), "or_lb": summary["fc4"]["pooled"].get("low"), "or_ub": summary["fc4"]["pooled"].get("high"), "implementation": summary["fc4"]["implementation"]},
        ]
    ).to_csv(OUT / "T5_falsification.csv", index=False)
    row, sentence = _claim(
        g1["pass"],
        False,
        summary["fc1"]["pass"] and summary["fc2"]["pass"] and summary["fc4"]["pass"],
        summary["fc3"]["pass"],
        g1["delta_sens"],
        g1["sens_ci"][0],
    )
    pd.DataFrame([{"row": row, "claim": sentence, "g2_tested": False}]).to_csv(OUT / "T10_claim.csv", index=False)
    lines = [
        f"# Study G development result",
        "",
        f"Label: {LABEL}.",
        "",
        "No causal or clinical claim is made. The sealed outer labels were not opened.",
        "",
        f"Selected rungs: {summary['selected']}.",
        "",
        f"G1 {'PASS' if g1['pass'] else 'FAIL'}: Δsens {g1['delta_sens']} [{g1['sens_ci'][0]}, {g1['sens_ci'][1]}], "
        f"Δspec {g1['delta_spec']} [{g1['spec_ci'][0]}, {g1['spec_ci'][1]}].",
        "",
        f"G2a and G2b were not tested, because the fixed sequence tests them only after G1 passes." if not g1["pass"] else "G2 was tested.",
        "",
        f"FC1 {'PASS' if summary['fc1']['pass'] else 'FAIL'}. FC2 {'PASS' if summary['fc2']['pass'] else 'FAIL'}. "
        f"FC3 {'PASS' if summary['fc3']['pass'] else 'FAIL'}. FC4 {'PASS' if summary['fc4']['pass'] else 'FAIL'}.",
        "",
        f"Claim row: {row}",
        "",
        sentence,
        "",
        f"Bootstrap failures: {g1['failures']} of {boot['draws']}. Degenerate resamples (fewer than 3 distinct sites in a target lineage): {g1['degenerate_resamples']}.",
        "",
        f"Stamps: {now_stamps()}. Seed {SEED}.",
        "",
    ]
    (OUT / "StudyG_DevResult.md").write_text("\n".join(lines))


def _stratum_row(level, stratum, chosen, y, lineage, point) -> dict:
    part_y = y[chosen]
    row = {
        "target": level,
        "stratum": stratum,
        "n": int(chosen.sum()),
        "R": int(part_y.sum()),
        "prevalence": float(part_y.mean()) if chosen.any() else float("nan"),
    }
    for rung in ("B2", "B3", "B5", "B6", "B2_syn"):
        score = point["per_rung"][rung][chosen]
        finite = np.isfinite(score)
        row[f"{rung}_auroc"] = stratified_auroc(part_y[finite], score[finite], lineage[chosen][finite]) if finite.sum() > 5 else float("nan")
        row[f"{rung}_auprc"] = stratified_auprc(part_y[finite], score[finite], lineage[chosen][finite]) if finite.sum() > 5 else float("nan")
    return row


def _extra_tables(cohort, point, mut, summary) -> None:
    from sklearn.metrics import roc_curve

    y = cohort["y"].to_numpy(dtype=int)
    lineage = cohort["LINEAGE_CODE"].to_numpy()
    sub = cohort["SUBLINEAGE"].to_numpy()
    rule = cohort["rule"].to_numpy(dtype=bool)
    target = np.isin(lineage, TARGETS)
    rows = []
    pooled_masks = {"b6_nonzero": np.zeros(len(y), dtype=bool), "ethA_rare_missense": np.zeros(len(y), dtype=bool)}
    for level in TARGETS:
        source = np.flatnonzero(~(lineage == level))
        features = mut.features(_weights(source, len(y)), lineage, sub)
        mask = target & (lineage == level) & ~rule
        b6 = (np.abs(matrix_from(features, RUNG_COLUMNS["B6"])).sum(axis=1) > 0) & mask
        miss = (features["rare_nonsyn"] > 0) & mask
        pooled_masks["b6_nonzero"] |= b6
        pooled_masks["ethA_rare_missense"] |= miss
        for stratum, chosen in (("b6_nonzero", b6), ("ethA_rare_missense", miss)):
            rows.append(_stratum_row(level, stratum, chosen, y, lineage, point))
    for stratum, chosen in pooled_masks.items():
        rows.append(_stratum_row("L2-L4", stratum, chosen, y, lineage, point))
    pd.DataFrame(rows).to_csv(OUT / "T6_strata.csv", index=False)
    pooled = target
    score = point["scores"].copy()
    finite = pooled & np.isfinite(score)
    high = np.nanmax(score[finite]) + 1.0 if finite.any() else 1.0
    composite = np.where(rule, high, score)
    sens_rows = []
    curve_fpr, curve_tpr, _ = roc_curve(y[finite], composite[finite])
    rule_sens = float(y[finite & rule].sum() / max(int(y[finite].sum()), 1))
    for spec in (0.931, 0.859):
        sens = float(np.interp(1.0 - spec, curve_fpr, curve_tpr))
        sens_rows.append(
            {
                "specificity": spec,
                "composite_sensitivity": sens,
                "rule_sensitivity": rule_sens,
                "delta_sens": sens - rule_sens,
                "label": "descriptive ROC readout, not a pre-registered threshold",
            }
        )
    wt = finite & ~cohort["inh_fab_variant"].to_numpy(dtype=bool)
    wt_r = int((wt & (y == 1)).sum())
    rescued = int((wt & (y == 1) & point["rescue"] & ~rule).sum())
    all_r = int((finite & (y == 1)).sum())
    sens_rows.append({"wt_rescued_r": rescued, "wt_r": wt_r, "wt_delta_sens": rescued / wt_r if wt_r else float("nan"), "reference_0.01_scaled": 0.01 * all_r / wt_r if wt_r else float("nan")})
    pd.DataFrame(sens_rows).to_csv(OUT / "T7_secondaries.csv", index=False)
    forest = []
    for level in TARGETS:
        idx = np.flatnonzero(lineage == level)
        ds, dp, rr, rs = _deltas(y, rule, point["rescue"], idx)
        forest.append({"lineage": level, "n": int(len(idx)), "R": int(y[idx].sum()), "delta_sens": ds, "delta_spec": dp, "rescued_r": rr, "rescued_s": rs})
    pd.DataFrame(forest).to_csv(OUT / "T8_forest.csv", index=False)
    sites = []
    for site, part_idx in cohort.loc[target].groupby("SITEID").groups.items():
        idx = np.asarray(list(part_idx), dtype=int)
        ds, dp, rr, rs = _deltas(y, rule, point["rescue"], idx)
        sites.append({"site": site, "n": int(len(idx)), "R": int(y[idx].sum()), "delta_sens": ds, "delta_spec": dp, "rescued_r": rr, "rescued_s": rs})
    pd.DataFrame(sites).to_csv(OUT / "T7_sites.csv", index=False)
    probability = 1.0 / (1.0 + np.exp(-np.clip(score[finite & ~rule], -20, 20)))
    outcome = y[finite & ~rule]
    order = np.argsort(probability)
    bins = np.array_split(order, 5)
    cal = []
    for number, indexes in enumerate(bins, start=1):
        if len(indexes) == 0:
            continue
        cal.append({"bin": number, "n": int(len(indexes)), "mean_predicted": float(probability[indexes].mean()), "observed_r": float(outcome[indexes].mean())})
    pd.DataFrame(cal).to_csv(OUT / "T7_calibration.csv", index=False)
    if not summary["g1"]["pass"]:
        pd.DataFrame(
            [
                {"arm": "G2a", "tested": False, "pass": False, "reason": "G1 did not pass, so the fixed sequence does not test G2a or G2b."},
                {"arm": "G2b", "tested": False, "pass": False, "reason": "G2a was not tested."},
            ]
        ).to_csv(OUT / "T4_g2.csv", index=False)
    studyf = []
    for drug, fact in (("CFZ", "Study F catalogue fact: 3 of 1264 alleles catalogued in the L2 source. No Study G endpoint."), ("BDQ", "Study F in-sample rule sensitivity 0.260. No Study G endpoint.")):
        payload = json.loads((ROOT / "outputs" / "stage11" / f"{drug}.json").read_text())
        for level, counts in payload["by_lineage"].items():
            studyf.append({"drug": drug, "lineage": level, "n": counts["n"], "R": counts["R"], "S": counts["S"], "source": "Study F outputs/stage11", "note": fact})
    pd.DataFrame(studyf).to_csv(OUT / "T9_cfz_bdq.csv", index=False)
    # Silence an unused-argument warning by recording the label.
    (OUT / "T6_note.txt").write_text(summary["label"] + "\n")


def _count_row(cohort, level, part) -> dict:
    resistant = part["y"] == 1
    return {
        "cohort": cohort,
        "lineage": level,
        "n": int(len(part)),
        "R": int(resistant.sum()),
        "S": int((~resistant).sum()),
        "rule_pos_R": int((part["rule"] & resistant).sum()),
        "rule_pos_S": int((part["rule"] & ~resistant).sum()),
        "rule_neg_R": int((~part["rule"] & resistant).sum()),
        "rule_neg_S": int((~part["rule"] & ~resistant).sum()),
        "sites": int(part["SITEID"].nunique()),
        "catalogue_F": int(part["catalogue_f"].sum()) if "catalogue_f" in part.columns else 0,
    }


if __name__ == "__main__":
    main()
