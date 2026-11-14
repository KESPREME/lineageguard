"""Gate 0 for Study G. No model is fit. No sealed file is read.

Label on every result: post-hoc-informed internal validation after Study F.
"""

from __future__ import annotations

import ast
import json
from pathlib import Path

import pandas as pd

from core.paths import RAW, ROOT, assert_development_path
from data_build.io_tables import read_table
from features.studyg import (
    FROZEN_FEATURE_HASHES,
    EthCatalogue,
    frozen_feature_hashes,
    load_eth_mutations,
    parse_route,
    route_table,
    stage1_calls,
)

OUT = ROOT / "outputs" / "studyG"
PREDICTIONS_NAME = "WHO-UCN-GTB-PCI-2023.5"


def _predictions() -> pd.DataFrame:
    frame = pd.read_parquet(assert_development_path(RAW / "cryptic" / "PREDICTIONS.parquet")).reset_index()
    keep = frame["DRUG"].astype(str).eq("ETH") & frame["CATALOGUE_NAME"].astype(str).eq(PREDICTIONS_NAME)
    out = frame.loc[keep, ["UNIQUEID", "PREDICTION"]].copy()
    out["UNIQUEID"] = out["UNIQUEID"].astype(str)
    out["PREDICTION"] = out["PREDICTION"].astype(str)
    return out


def _effects_r_entries() -> pd.DataFrame:
    frame = pd.read_parquet(assert_development_path(RAW / "cryptic" / "EFFECTS.parquet")).reset_index()
    keep = frame["DRUG"].astype(str).eq("ETH") & frame["CATALOGUE_NAME"].astype(str).eq(PREDICTIONS_NAME)
    part = frame.loc[keep, ["UNIQUEID", "GENE", "MUTATION", "PREDICTION", "EVIDENCE"]].copy()

    def hgvs(text: object) -> str | None:
        if not isinstance(text, str) or not text.startswith("{"):
            return None
        try:
            value = ast.literal_eval(text)
        except (SyntaxError, ValueError):
            return None
        if not isinstance(value, dict):
            return None
        found = value.get("WHO HGVS")
        return str(found) if found else None

    part["hgvs"] = part["EVIDENCE"].map(hgvs)
    return part


def g0a(routed: pd.DataFrame, catalogue: EthCatalogue, predictions: pd.DataFrame) -> dict:
    called = stage1_calls(routed, catalogue)
    ours = predictions["UNIQUEID"].isin(called)
    reference = predictions["PREDICTION"].eq("R")
    agree = ours.to_numpy() == reference.to_numpy()
    both_r = int((ours & reference).sum())
    reference_r = int(reference.sum())
    confusion = pd.DataFrame(
        [
            {"ours": "R", "predictions": "R", "n": both_r},
            {"ours": "R", "predictions": "not-R", "n": int((ours & ~reference).sum())},
            {"ours": "not-R", "predictions": "R", "n": int((~ours & reference).sum())},
            {"ours": "not-R", "predictions": "not-R", "n": int((~ours & ~reference).sum())},
        ]
    )
    disagree_ids = set(predictions.loc[~agree, "UNIQUEID"])
    variants = (
        routed.loc[routed["UNIQUEID"].isin(disagree_ids)]
        .groupby("UNIQUEID")
        .apply(lambda part: ";".join(f"{gene}:{mutation}" for gene, mutation in zip(part["GENE"], part["MUTATION"])), include_groups=False)
        if disagree_ids
        else pd.Series(dtype=str)
    )
    rows = predictions.loc[~agree, ["UNIQUEID", "PREDICTION"]].copy()
    rows["ours"] = rows["UNIQUEID"].isin(called).map({True: "R", False: "not-R"})
    rows["variants"] = rows["UNIQUEID"].map(variants).fillna("")
    agreement = float(agree.mean()) if len(predictions) else float("nan")
    recall = both_r / reference_r if reference_r else float("nan")
    return {
        "n": int(len(predictions)),
        "agreement": agreement,
        "r_recall": recall,
        "reference_r": reference_r,
        "pass": bool(agreement >= 0.99 and recall >= 0.97),
        "confusion": confusion,
        "disagreements": rows,
    }


def _phenotype_cohort() -> tuple[pd.DataFrame, int]:
    phenotypes = read_table(assert_development_path(RAW / "cryptic" / "UKMYC_PHENOTYPES.parquet"))
    plates = read_table(assert_development_path(RAW / "cryptic" / "UKMYC_PLATES.parquet"))
    genomes = read_table(assert_development_path(RAW / "cryptic" / "GENOMES.parquet"))
    rows = phenotypes[(phenotypes["DRUG"].astype(str) == "ETH") & (phenotypes["READINGDAY"] == 14)].copy()
    plates = plates.loc[plates["READINGDAY"] == 14, ["UNIQUEID", "TRUST_PHENOTYPES", "DUPLICATED_IMAGE", "SITEID"]]
    rows = rows.merge(plates, on="UNIQUEID", how="inner", suffixes=("", "_plate"))
    rows = rows[
        (rows["PHENOTYPE_QUALITY"].astype(str) == "HIGH")
        & (rows["TRUST_PHENOTYPES"] == True)  # noqa: E712
        & (rows["DUPLICATED_IMAGE"] == False)  # noqa: E712
    ]
    genomes = genomes[["UNIQUEID", "LINEAGE", "SUBLINEAGE"]]
    rows = rows.merge(genomes, on="UNIQUEID", how="inner")
    lineage = {"lineage1": "L1", "lineage2": "L2", "lineage3": "L3", "lineage4": "L4"}
    rows = rows[rows["LINEAGE"].isin(lineage)]
    rows["LINEAGE_CODE"] = rows["LINEAGE"].map(lineage)
    failed = rows["BINARY_PHENOTYPE"].astype(str).eq("F")
    n_failed = int(failed.sum())
    rows = rows.loc[~failed].copy()
    rows["y"] = rows["BINARY_PHENOTYPE"].astype(str).eq("R").astype(int)
    rows["UNIQUEID"] = rows["UNIQUEID"].astype(str)
    return rows, n_failed


def g0b(called: set[str]) -> dict:
    cohort, n_failed = _phenotype_cohort()
    # U is not-R. R and S keep their phenotype. F is excluded and counted.
    predicted = cohort["UNIQUEID"].isin(called)
    y = cohort["y"].to_numpy().astype(bool)
    pred = predicted.to_numpy()
    tp = int((pred & y).sum())
    fn = int((~pred & y).sum())
    tn = int((~pred & ~y).sum())
    fp = int((pred & ~y).sum())
    sensitivity = tp / (tp + fn) if (tp + fn) else float("nan")
    specificity = tn / (tn + fp) if (tn + fp) else float("nan")
    return {
        "n": int(len(cohort)),
        "n_failed_excluded": n_failed,
        "sensitivity": sensitivity,
        "specificity": specificity,
        "tp": tp,
        "fn": fn,
        "tn": tn,
        "fp": fp,
        "pass_sensitivity": bool(0.65 <= sensitivity <= 0.85),
        "pass_specificity": bool(0.80 <= specificity <= 0.97),
        "pass_floor": bool(sensitivity >= 0.20),
    }


def g0e(routed: pd.DataFrame, catalogue: EthCatalogue, effects: pd.DataFrame) -> pd.DataFrame:
    resistant = effects[effects["PREDICTION"].astype(str).eq("R") & effects["hgvs"].notna()]
    produced = sorted(set(resistant["hgvs"].astype(str)))
    group12 = set(catalogue.group12()["who_variant"].astype(str))
    assigned: set[str] = set()
    for record in routed.itertuples(index=False):
        if record.is_null:
            continue
        route = parse_route(record.GENE, record.base if record.is_minor else record.MUTATION)
        entry = catalogue.entry_for(route)
        if entry:
            assigned.add(entry)
    rows = []
    for entry in sorted(group12 | set(produced)):
        if entry == "ethA_LoF" or entry == "ethA_p.Met1?":
            klass = "LoF-rule"
        elif entry in assigned:
            klass = "matched"
        elif entry not in assigned:
            klass = "zero-carrier"
        else:
            klass = "unexplained"
        rows.append(
            {
                "entry": entry,
                "in_group12": entry in group12,
                "gnomonicus_r": entry in produced,
                "klass": klass,
            }
        )
    table = pd.DataFrame(rows)
    if (table["klass"] == "unexplained").any():
        return table
    # A group 1+2 row classed zero-carrier must not have a mutation our grammar assigns to it.
    # That is already how the class was chosen. Produced entries must not be zero-carrier.
    missed = table[table["gnomonicus_r"] & table["klass"].eq("zero-carrier")]
    if len(missed):
        table.loc[missed.index, "klass"] = "unexplained"
    return table


def run_gate0() -> dict:
    OUT.mkdir(parents=True, exist_ok=True)
    hashes = frozen_feature_hashes(ROOT)
    hash_ok = hashes == FROZEN_FEATURE_HASHES
    catalogue = EthCatalogue.load(assert_development_path(RAW / "who" / "web_annex_b.bin"))
    mutations = load_eth_mutations(assert_development_path(RAW / "cryptic" / "MUTATIONS.parquet"))
    routed = route_table(mutations)
    predictions = _predictions()
    effects = _effects_r_entries()
    part_a = g0a(routed, catalogue, predictions)
    part_a["confusion"].to_csv(OUT / "g0a_confusion.csv", index=False)
    part_a["disagreements"].to_csv(OUT / "g0a_disagreements.csv", index=False)
    called = stage1_calls(routed, catalogue)
    part_b = g0b(called)
    routing = routed.groupby(["GENE", "kind"]).size().reset_index(name="n")
    routing.to_csv(OUT / "g0c_routing_counts.csv", index=False)
    entries = g0e(routed, catalogue, effects)
    entries.to_csv(OUT / "g0e_entries.csv", index=False)
    produced = int(entries["gnomonicus_r"].sum())
    unexplained = int((entries["klass"] == "unexplained").sum())
    summary = {
        "label": "post-hoc-informed internal validation after Study F",
        "G0-a": {
            "n": part_a["n"],
            "agreement": part_a["agreement"],
            "r_recall": part_a["r_recall"],
            "reference_r": part_a["reference_r"],
            "pass": part_a["pass"],
        },
        "G0-b": part_b,
        "G0-c": {
            "input_rows": int(len(mutations)),
            "routed_rows": int(len(routed)),
            "pass_counts_equal": int(len(mutations)) == int(len(routed)),
        },
        "G0-d": {"sensitivity": part_b["sensitivity"], "pass": part_b["pass_floor"]},
        "G0-e": {
            "gnomonicus_r_entries": produced,
            "unexplained": unexplained,
            "pass": unexplained == 0 and produced == 78,
        },
        "G0-f": {"hashes": hashes, "pass": hash_ok},
    }
    summary["pass"] = bool(
        summary["G0-a"]["pass"]
        and part_b["pass_sensitivity"]
        and part_b["pass_specificity"]
        and part_b["pass_floor"]
        and summary["G0-c"]["pass_counts_equal"]
        and summary["G0-e"]["pass"]
        and summary["G0-f"]["pass"]
    )
    (OUT / "g0_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    return summary


def main() -> None:
    summary = run_gate0()
    print(json.dumps(summary, indent=2))
    if not summary["pass"]:
        (OUT / "GATE0_FAIL.md").write_text(
            "\n".join(
                [
                    "# Gate 0 failed",
                    "",
                    "Label: post-hoc-informed internal validation after Study F.",
                    "",
                    "No Study G model was fit. The numbers below are the gate output.",
                    "",
                    "```json",
                    json.dumps(summary, indent=2),
                    "```",
                    "",
                ]
            )
        )
        raise SystemExit(1)


if __name__ == "__main__":
    main()
