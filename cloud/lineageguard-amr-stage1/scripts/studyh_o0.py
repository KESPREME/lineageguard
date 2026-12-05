"""Study H step A, parts A1 and A2.

A1 repeats the Study G pre-registered sensitivity analyses that were not in
StudyG_DevResult.md. A2 dumps the frozen L2 B2 scores. No rung, penalty, or
margin is changed. Label: post-hoc-informed internal validation after Study F.
"""

from __future__ import annotations

import json
import os
from pathlib import Path

import numpy as np
import pandas as pd

from core.paths import RAW, ROOT, assert_development_path
from core.timeutil import now_stamps
from eval.studyg_fit import (
    RUNG_COLUMNS,
    SEED,
    MutationTable,
    build_mutation_frame,
    expected_flags,
    fit_scores,
    flag_scores,
    matrix_from,
    operating_point,
    resample_indices,
    site_groups,
    tie_uniforms,
)
from features.matrix import passes_allele_frequency
from features.studyg import EthCatalogue, load_eth_mutations, load_structure, route_table, stage1_calls
from scripts.studyg_gate0 import _predictions
from scripts.studyg_run import LINEAGES, TARGETS, _cohort, _deltas, _fold_apply, _source_index, _weights

OUT = ROOT / "outputs" / "studyH" / "O0"
LABEL = "pre-registered sensitivity, reported late"
MARKERS = ("S266R", "N345K", "A381P", "P334A")
SELECTED = {"L2": "B2", "L3": "B3", "L4": "B3"}


def _load():
    catalogue = EthCatalogue.load(assert_development_path(RAW / "who" / "web_annex_b.bin"))
    mutations = load_eth_mutations(assert_development_path(RAW / "cryptic" / "MUTATIONS.parquet"))
    routed = route_table(mutations)
    called = stage1_calls(routed, catalogue)
    failed = set(_predictions().loc[lambda frame: frame["PREDICTION"].eq("F"), "UNIQUEID"])
    full = _cohort(called, failed)
    cohort = full.loc[~full["catalogue_f"]].reset_index(drop=True)
    structure = load_structure(ROOT / "prereg" / "g_structure" / "AF-P9WNF9-F1_v6_residues.csv")
    table = build_mutation_frame(routed, cohort, structure)
    return routed, cohort, table


def _stratum(marker: bool, other_etha: bool, rare_nonsyn: float, lof: float, upstream: float) -> str:
    if marker and not other_etha and lof == 0 and upstream == 0:
        return "1_marker_only"
    if marker:
        return "2_marker_plus_other"
    if rare_nonsyn > 0 and lof == 0 and upstream == 0:
        return "3_nonmarker_missense_only"
    if lof > 0 or upstream > 0:
        return "4_lof_or_promoter"
    return "5_other"


def _apply_variant(scores, y, rule, uniforms, source, target, spend: float, mode: str):
    source_s = source[(~rule[source]) & (y[source] == 0)]
    q = spend * float((y[source] == 0).sum()) / max(len(source_s), 1)
    if mode == "target_quantile":
        pool = target[~rule[target]]
        tau, fraction = operating_point(scores[pool], q)
    else:
        tau, fraction = operating_point(scores[source_s], q)
    if mode == "expected_value":
        above = scores > tau + 1e-12
        tied = np.abs(scores - tau) <= 1e-12
        credit = above.astype(float) + tied.astype(float) * fraction
        credit = credit * (~rule)
    else:
        credit = flag_scores(scores, tau, fraction, uniforms).astype(float) * (~rule)
    binary = credit > 0
    ds, dp, rr, rs = _deltas(y, rule, binary, target)
    if mode == "expected_value":
        part_y = y[target]
        part_rule = rule[target]
        part_c = credit[target]
        resistant = part_y == 1
        susceptible = ~resistant
        added = part_c * (~part_rule)
        rr = float(added[resistant].sum())
        rs = float(added[susceptible].sum())
        if resistant.any() and susceptible.any():
            new = part_rule.astype(float) + added
            ds = float(new[resistant].mean() - part_rule[resistant].mean())
            dp = float((1.0 - new[susceptible]).mean() - (~part_rule[susceptible]).mean())
    return {
        "tau": tau,
        "tie_probability": fraction,
        "q": q,
        "source_spend": expected_flags(scores[source_s], tau, fraction) / max(int((y[source] == 0).sum()), 1),
        "delta_sens": ds,
        "delta_spec": dp,
        "rescued_r": rr,
        "rescued_s": rs,
        "credit": credit,
    }


def run_audit(routed: pd.DataFrame, cohort: pd.DataFrame, table: MutationTable) -> dict:
    y = cohort["y"].to_numpy(dtype=int)
    lineage = cohort["LINEAGE_CODE"].to_numpy()
    sub = cohort["SUBLINEAGE"].to_numpy()
    rule = cohort["rule"].to_numpy(dtype=bool)
    uniforms = tie_uniforms(cohort["UNIQUEID"].to_numpy())
    source = _source_index(lineage, [level for level in LINEAGES if level != "L2"])
    applied = _fold_apply(table, y, lineage, sub, rule, uniforms, cohort["rif_r"].to_numpy(dtype=bool), source, RUNG_COLUMNS["B2"], 0.015)
    features = applied["features"]
    l2 = np.flatnonzero(lineage == "L2")
    ds, dp, rescued_r, rescued_s = _deltas(y, rule, applied["rescue"], l2)
    alleles: dict[int, list[str]] = {}
    inh_fab: dict[int, int] = {}
    index = {sample: i for i, sample in enumerate(cohort["UNIQUEID"].astype(str))}
    for record in routed.itertuples(index=False):
        isolate = index.get(str(record.UNIQUEID))
        if isolate is None or record.is_null or record.is_minor:
            continue
        if not passes_allele_frequency(float(record.frs) if record.frs == record.frs else float("nan"), False, False, 0.75):
            continue
        if record.GENE == "ethA":
            alleles.setdefault(isolate, []).append(str(record.base))
        elif record.GENE in {"inhA", "fabG1"} and record.kind not in {"synonymous", "other"}:
            inh_fab[isolate] = inh_fab.get(isolate, 0) + 1
    rows = []
    tau = float(applied["tau"])
    fraction = float(applied["fraction"])
    single = []
    for isolate in l2:
        present = alleles.get(int(isolate), [])
        markers = [token for token in present if token in MARKERS]
        other = [token for token in present if token not in MARKERS]
        score = float(applied["scores"][isolate])
        if score > tau + 1e-12:
            tier = "ABOVE"
        elif abs(score - tau) <= 1e-12:
            tier = "TIED"
        else:
            tier = "BELOW"
        lof = float(features["lof"][isolate])
        upstream = float(features["upstream"][isolate])
        rare = float(features["rare_nonsyn"][isolate])
        if lof == 0 and upstream == 0 and rare == 1:
            single.append(score)
        rows.append(
            {
                "isolate_id": cohort.at[int(isolate), "UNIQUEID"],
                "site": cohort.at[int(isolate), "SITEID"],
                "lineage": "L2",
                "sublineage": cohort.at[int(isolate), "SUBLINEAGE"],
                "y_ETH": int(y[isolate]),
                "stage1_call": int(rule[isolate]),
                "lof_weighted": lof,
                "promoter_class": upstream,
                "rare_nonsynonymous": rare,
                "ethA_alleles": ";".join(present),
                "clade_marker": bool(markers),
                "marker_id": ";".join(markers),
                "inhA_fabG1_nonsyn_count": int(inh_fab.get(int(isolate), 0)),
                "score": score,
                "tau": tau,
                "tier": tier,
                "tie_probability": fraction,
                "rng_draw": float(uniforms[isolate]),
                "rescued": int(bool(applied["rescue"][isolate])),
                "stratum": _stratum(bool(markers), bool(other), rare, lof, upstream),
            }
        )
    frame = pd.DataFrame(rows)
    OUT.mkdir(parents=True, exist_ok=True)
    frame.to_csv(OUT / "L2_isolate_audit.csv", index=False)
    rescued = frame[frame["rescued"].eq(1)]
    tab = (
        rescued.groupby(["stratum", "y_ETH"], as_index=False)
        .size()
        .rename(columns={"size": "n", "y_ETH": "resistant"})
    )
    tab["label"] = "post-hoc-informed internal validation after Study F"
    tab.to_csv(OUT / "L2_rescue_strata.csv", index=False)
    single_score = float(np.median(single)) if single else float("nan")
    summary = {
        "label": "post-hoc-informed internal validation after Study F",
        "rung": "B2",
        "tau": tau,
        "tie_probability": fraction,
        "delta_sens": ds,
        "delta_spec": dp,
        "rescued_r": int(rescued_r),
        "rescued_s": int(rescued_s),
        "single_rare_missense_n": len(single),
        "single_rare_missense_score": single_score,
        "tau_sits_on_single_rare_missense_tier": bool(single) and abs(single_score - tau) <= 1e-8,
        "tied_rescued_s": int(((rescued["tier"] == "TIED") & rescued["y_ETH"].eq(0)).sum()),
        "above_rescued_s": int(((rescued["tier"] == "ABOVE") & rescued["y_ETH"].eq(0)).sum()),
        "marker_rescued_s": int((rescued["clade_marker"] & rescued["y_ETH"].eq(0)).sum()),
        "inh_fab_rescued_s": int(((rescued["inhA_fabG1_nonsyn_count"] > 0) & rescued["y_ETH"].eq(0)).sum()),
        "reproduced_92_366": int(rescued_r) == 92 and int(rescued_s) == 366,
    }
    (OUT / "L2_audit_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    return summary


def _point_rows(cohort, table) -> list[dict]:
    y = cohort["y"].to_numpy(dtype=int)
    lineage = cohort["LINEAGE_CODE"].to_numpy()
    sub = cohort["SUBLINEAGE"].to_numpy()
    rule = cohort["rule"].to_numpy(dtype=bool)
    uniforms = tie_uniforms(cohort["UNIQUEID"].to_numpy())
    specs = (
        ("s_0.01", 0.01, "rng"),
        ("s_0.02", 0.02, "rng"),
        ("target_quantile_s_0.015", 0.015, "target_quantile"),
        ("expected_value_s_0.015", 0.015, "expected_value"),
    )
    stored = {}
    rows = []
    for target in TARGETS:
        source = _source_index(lineage, [level for level in LINEAGES if level != target])
        columns = RUNG_COLUMNS[SELECTED[target]]
        features = table.features(_weights(source, len(y)), lineage, sub)
        scores = fit_scores(matrix_from(features, columns), y, source[~rule[source]])
        target_idx = np.flatnonzero(lineage == target)
        stored[target] = (scores, source, target_idx, columns)
        for name, spend, mode in specs:
            applied = _apply_variant(scores, y, rule, uniforms, source, target_idx, spend, mode)
            rows.append(
                {
                    "analysis": name,
                    "target": target,
                    "rung": SELECTED[target],
                    "tau": applied["tau"],
                    "tie_probability": applied["tie_probability"],
                    "rescued_r": applied["rescued_r"],
                    "rescued_s": applied["rescued_s"],
                    "delta_sens": applied["delta_sens"],
                    "delta_spec": applied["delta_spec"],
                    "label": LABEL,
                }
            )
    return rows, stored, uniforms


def _bootstrap(cohort, table, draws: int) -> dict[tuple[str, str], list[tuple[float, float]]]:
    y = cohort["y"].to_numpy(dtype=int)
    lineage = cohort["LINEAGE_CODE"].to_numpy()
    sub = cohort["SUBLINEAGE"].to_numpy()
    rule = cohort["rule"].to_numpy(dtype=bool)
    uniforms = tie_uniforms(cohort["UNIQUEID"].to_numpy())
    groups = site_groups(lineage, cohort["SITEID"].astype(str).to_numpy())
    rng = np.random.default_rng(SEED)
    specs = (
        ("s_0.01", 0.01, "rng"),
        ("s_0.02", 0.02, "rng"),
        ("target_quantile_s_0.015", 0.015, "target_quantile"),
        ("expected_value_s_0.015", 0.015, "expected_value"),
    )
    store = {(name, target): [] for name, _, _ in specs for target in TARGETS + ["pooled"]}
    failures = 0
    for draw in range(draws):
        sampled = {}
        for level in LINEAGES:
            sampled[level], _ = resample_indices(groups, [level], rng)
        try:
            pieces = {name: [] for name, _, _ in specs}
            for target in TARGETS:
                source = np.concatenate([sampled[level] for level in LINEAGES if level != target and len(sampled[level])])
                columns = RUNG_COLUMNS[SELECTED[target]]
                features = table.features(_weights(source, len(y)), lineage, sub)
                scores = fit_scores(matrix_from(features, columns), y, source[~rule[source]])
                for name, spend, mode in specs:
                    applied = _apply_variant(scores, y, rule, uniforms, source, sampled[target], spend, mode)
                    store[(name, target)].append((applied["delta_sens"], applied["delta_spec"]))
                    pieces[name].append((y[sampled[target]], rule[sampled[target]], applied["credit"][sampled[target]]))
            for name, _, mode in specs:
                parts = pieces[name]
                cat_y = np.concatenate([part[0] for part in parts])
                cat_rule = np.concatenate([part[1] for part in parts])
                cat_c = np.concatenate([part[2] for part in parts])
                resistant = cat_y == 1
                susceptible = ~resistant
                added = cat_c * (~cat_rule)
                new = cat_rule.astype(float) + added
                ds = float(new[resistant].mean() - cat_rule[resistant].mean())
                dp = float((1.0 - new[susceptible]).mean() - (~cat_rule[susceptible]).mean())
                store[(name, "pooled")].append((ds, dp))
        except Exception:
            failures += 1
            for key in store:
                store[key].append((np.nan, np.nan))
        if draw and draw % 250 == 0:
            print("sensitivity bootstrap", draw, "failures", failures, flush=True)
    store["failures"] = failures
    store["draws"] = draws
    return store


def _ci(values: list[tuple[float, float]]) -> tuple[float, float, float, float]:
    arr = np.asarray(values, dtype=float)
    sens = arr[:, 0]
    spec = arr[:, 1]
    sens = sens[np.isfinite(sens)]
    spec = spec[np.isfinite(spec)]
    if sens.size == 0 or spec.size == 0:
        return (float("nan"),) * 4
    return (
        float(np.percentile(sens, 2.5)),
        float(np.percentile(sens, 97.5)),
        float(np.percentile(spec, 2.5)),
        float(np.percentile(spec, 97.5)),
    )


def run_sensitivity(cohort, table, draws: int) -> pd.DataFrame:
    rows, _, _ = _point_rows(cohort, table)
    sampled = _bootstrap(cohort, table, draws)
    out = []
    for row in rows:
        key = (row["analysis"], row["target"])
        low_s, high_s, low_p, high_p = _ci(sampled[key])
        row = dict(row)
        row.update({"sens_lb95": low_s, "sens_ub95": high_s, "spec_lb95": low_p, "spec_ub95": high_p})
        out.append(row)
    # pooled point from the same credit definition, recomputed once on the real data
    pooled = _pooled_point(cohort, table)
    for row in pooled:
        low_s, high_s, low_p, high_p = _ci(sampled[(row["analysis"], "pooled")])
        row.update({"sens_lb95": low_s, "sens_ub95": high_s, "spec_lb95": low_p, "spec_ub95": high_p})
        out.append(row)
    frame = pd.DataFrame(out)
    frame.to_csv(OUT / "G_sensitivity.csv", index=False)
    (OUT / "G_sensitivity_bootstrap.json").write_text(
        json.dumps({"draws": sampled["draws"], "failures": sampled["failures"], "seed": SEED, "label": LABEL}, indent=2) + "\n"
    )
    return frame


def _pooled_point(cohort, table) -> list[dict]:
    y = cohort["y"].to_numpy(dtype=int)
    lineage = cohort["LINEAGE_CODE"].to_numpy()
    sub = cohort["SUBLINEAGE"].to_numpy()
    rule = cohort["rule"].to_numpy(dtype=bool)
    uniforms = tie_uniforms(cohort["UNIQUEID"].to_numpy())
    specs = (
        ("s_0.01", 0.01, "rng"),
        ("s_0.02", 0.02, "rng"),
        ("target_quantile_s_0.015", 0.015, "target_quantile"),
        ("expected_value_s_0.015", 0.015, "expected_value"),
    )
    pieces = {name: [] for name, _, _ in specs}
    for target in TARGETS:
        source = _source_index(lineage, [level for level in LINEAGES if level != target])
        target_idx = np.flatnonzero(lineage == target)
        columns = RUNG_COLUMNS[SELECTED[target]]
        features = table.features(_weights(source, len(y)), lineage, sub)
        scores = fit_scores(matrix_from(features, columns), y, source[~rule[source]])
        for name, spend, mode in specs:
            applied = _apply_variant(scores, y, rule, uniforms, source, target_idx, spend, mode)
            pieces[name].append((y[target_idx], rule[target_idx], applied["credit"][target_idx], SELECTED[target]))
    rows = []
    for name, _, _ in specs:
        parts = pieces[name]
        cat_y = np.concatenate([part[0] for part in parts])
        cat_rule = np.concatenate([part[1] for part in parts])
        cat_c = np.concatenate([part[2] for part in parts])
        resistant = cat_y == 1
        susceptible = ~resistant
        added = cat_c * (~cat_rule)
        new = cat_rule.astype(float) + added
        rows.append(
            {
                "analysis": name,
                "target": "pooled",
                "rung": "per-fold",
                "tau": np.nan,
                "tie_probability": np.nan,
                "rescued_r": float(added[resistant].sum()),
                "rescued_s": float(added[susceptible].sum()),
                "delta_sens": float(new[resistant].mean() - cat_rule[resistant].mean()),
                "delta_spec": float((1.0 - new[susceptible]).mean() - (~cat_rule[susceptible]).mean()),
                "label": LABEL,
            }
        )
    return rows


def main():
    os.environ["OMP_NUM_THREADS"] = "1"
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    os.environ["MKL_NUM_THREADS"] = "1"
    os.environ["NUMEXPR_NUM_THREADS"] = "1"
    draws = int(os.environ.get("STUDYH_BOOT", "5000"))
    OUT.mkdir(parents=True, exist_ok=True)
    routed, cohort, table = _load()
    audit = run_audit(routed, cohort, table)
    print("audit", json.dumps(audit), flush=True)
    if not audit["reproduced_92_366"]:
        (OUT / "L2_AUDIT_STOP.md").write_text(
            "The frozen L2 B2 refit did not reproduce 92 resistant and 366 susceptible rescues. "
            f"Got {audit['rescued_r']} and {audit['rescued_s']}. No further Study H step was run.\n"
        )
        raise SystemExit(2)
    frame = run_sensitivity(cohort, table, draws)
    print(frame.to_string(index=False), flush=True)
    print("stamps", now_stamps(), flush=True)


if __name__ == "__main__":
    main()
