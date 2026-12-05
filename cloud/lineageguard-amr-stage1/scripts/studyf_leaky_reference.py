"""Leaky WHO v2 reference rates for Study F. Not a model feature and not a fit."""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from features.consequence import consequence, is_confident_call
from features.matrix import passes_allele_frequency
from scripts.stage2_pilot import _mutations
from scripts.studyf_run import _calls, _clade_and_catalogue, _cohort, _leaky_mask  # noqa: E402
WHO = {"ETH": "Ethionamide", "CFZ": "Clofazimine", "BDQ": "Bedaquiline"}


def _block(y: np.ndarray, call: np.ndarray, mask: np.ndarray) -> dict:
    labels = y[mask]
    called = call[mask]
    tp = int(((labels == 1) & called).sum())
    fn = int(((labels == 1) & ~called).sum())
    tn = int(((labels == 0) & ~called).sum())
    fp = int(((labels == 0) & called).sum())
    return {
        "n": int(mask.sum()),
        "resistant": int(labels.sum()),
        "called_resistant": int(called.sum()),
        "sensitivity": None if tp + fn == 0 else tp / (tp + fn),
        "specificity": None if tn + fp == 0 else tn / (tn + fp),
        "ppv": None if tp + fp == 0 else tp / (tp + fp),
        "tp": tp,
        "fp": fp,
        "tn": tn,
        "fn": fn,
    }


def _codon_missing(value) -> bool:
    return value is None or (isinstance(value, float) and value != value)


def _feature_table(model, expert: list[str]) -> dict:
    """Presence of candidate-gene calls in the model feature table."""
    by_gene: dict[str, dict[str, int]] = {}
    missing = {"rows": 0, "upstream_indel": 0, "other": 0, "by_gene": {}}
    if model.empty:
        return {"rows": 0, "by_gene": by_gene, "expert_truncating_missing_codon": missing}
    for record in model.itertuples(index=False):
        gene = str(record.gene)
        kind = str(record.kind)
        slot = by_gene.setdefault(gene, {})
        slot[kind] = slot.get(kind, 0) + 1
        truncating = kind in {"nonsense", "frameshift", "start_loss"}
        if truncating and gene in expert and _codon_missing(record.codon):
            missing["rows"] += 1
            missing["by_gene"][gene] = missing["by_gene"].get(gene, 0) + 1
            text = str(record.mutation)
            upstream = False
            if "_ins_" in text or "_del_" in text:
                head = text.split("_", 1)[0]
                if head.lstrip("-").isdigit() and int(head) <= 0:
                    upstream = True
            if upstream:
                missing["upstream_indel"] += 1
            else:
                missing["other"] += 1
    return {"rows": int(len(model)), "by_gene": by_gene, "expert_truncating_missing_codon": missing}


def _minor_notation(cohort, genes: list[str]) -> dict:
    """Minor-allele strings are not confident calls. The 0.75 rule is unchanged."""
    table = _mutations(genes, set(cohort["UNIQUEID"].astype(str)))
    minor = table["IS_MINOR"].fillna(False).astype(bool)
    null = table["IS_NULL"].fillna(False).astype(bool)
    frs = pd.to_numeric(table["FRS"], errors="coerce")
    kept = 0
    dropped = 0
    for record in table.itertuples(index=False):
        if not is_confident_call(str(record.MUTATION)):
            continue
        if consequence(str(record.MUTATION)) == "other":
            continue
        value = float(record.FRS) if pd.notna(record.FRS) else float("nan")
        if passes_allele_frequency(value, bool(record.IS_NULL), bool(record.IS_MINOR), 0.75):
            kept += 1
        else:
            dropped += 1
    return {
        "mutation_rows": int(len(table)),
        "is_null": int(null.sum()),
        "is_minor": int(minor.sum()),
        "frs_below_0.75": int((frs.notna() & (frs < 0.75) & ~null).sum()),
        "missing_frs_and_minor": int((frs.isna() & minor & ~null).sum()),
        "confident_calls_kept": kept,
        "confident_calls_dropped_by_frequency": dropped,
        "note": "IS_MINOR rows in these genes are Z or minorindel strings. is_confident_call rejects them. No confident call was dropped by the 0.75 rule.",
    }


def _solo_gate(model, y, lineage, sublineage) -> dict:
    """Same source-only catalogue rule as the runner. Not a new threshold."""
    out = {}
    if model.empty:
        return out
    for target in ("L2", "L3", "L4", "L1"):
        source = np.flatnonzero(lineage != target)
        catalogued, clade, carrier_count = _clade_and_catalogue(model, source, y, lineage, sublineage)
        at_least_5 = sum(1 for count in carrier_count.values() if count >= 5)
        out[target] = {
            "alleles": len(carrier_count),
            "alleles_at_least_5": int(at_least_5),
            "clade_markers": len(clade),
            "catalogued": len(catalogued),
            "at_least_5_not_catalogued": int(at_least_5 - len(catalogued) - sum(1 for variant in clade if carrier_count.get(variant, 0) >= 5)),
        }
    return out


def main() -> None:
    plan = yaml.safe_load((ROOT / "config" / "studyf.yaml").read_text(encoding="utf-8"))
    out = {}
    for drug in ("ETH", "CFZ", "BDQ"):
        cohort, _counts = _cohort(drug, float(plan["drugs"]["ecoff_mg_l"][drug]))
        y = (cohort["BINARY_PHENOTYPE"].to_numpy() == "R").astype(int)
        lineage = cohort["LINEAGE_CODE"].astype(str).to_numpy()
        sublineage = cohort["SUBLINEAGE"].astype(str).to_numpy()
        model, observed = _calls(cohort, plan["genes"][drug])
        call, audit = _leaky_mask(observed, drug, WHO[drug], plan["genes"][drug], len(cohort))
        pooled = np.isin(lineage, ["L2", "L3", "L4"])
        out[drug] = {
            "label": "leaky_who_v2_grade_1_or_2",
            "note": "Reference only. Not a model feature. Promoter bases keep their reference letter. inhA upstream bases that sit nearer fabG1 are named on fabG1. Stops match a coding indel at that codon. Ambiguous X codons are not stops. Catalogue-key counts are how many grade 1 or 2 strings match at least one cohort row.",
            "audit": audit,
            "feature_table": _feature_table(model, list(plan["catalogue"]["expert_lof"][drug])),
            "minor_notation": _minor_notation(cohort, plan["genes"][drug]),
            "solo_gate": _solo_gate(model, y, lineage, sublineage),
            "pooled_L2_L3_L4": _block(y, call, pooled),
            "by_lineage": {lin: _block(y, call, lineage == lin) for lin in ("L1", "L2", "L3", "L4")},
        }
        summary = {
            "matched": audit.get("catalogue_keys_matched"),
            "grade12": audit.get("grade12_rows"),
            "sensitivity": out[drug]["pooled_L2_L3_L4"]["sensitivity"],
        }
        print(drug, summary, flush=True)
    path = ROOT / "outputs" / "stage11" / "leaky_reference.json"
    path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
