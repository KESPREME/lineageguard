"""Leaky WHO v2 reference rates for Study F. Not a model feature and not a fit."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import yaml

from scripts.studyf_run import _calls, _cohort, _leaky_mask

ROOT = Path(__file__).resolve().parents[1]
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


def main() -> None:
    plan = yaml.safe_load((ROOT / "config" / "studyf.yaml").read_text(encoding="utf-8"))
    out = {}
    for drug in ("ETH", "CFZ", "BDQ"):
        cohort, _counts = _cohort(drug, float(plan["drugs"]["ecoff_mg_l"][drug]))
        y = (cohort["BINARY_PHENOTYPE"].to_numpy() == "R").astype(int)
        lineage = cohort["LINEAGE_CODE"].astype(str).to_numpy()
        _model, observed = _calls(cohort, plan["genes"][drug])
        call, audit = _leaky_mask(observed, drug, WHO[drug], plan["genes"][drug], len(cohort))
        pooled = np.isin(lineage, ["L2", "L3", "L4"])
        out[drug] = {
            "label": "leaky_who_v2_grade_1_or_2",
            "note": "Reference only. Not a model feature. Promoter bases keep their reference letter. inhA upstream bases that sit nearer fabG1 are named on fabG1. Stops match a coding indel at that codon. Ambiguous X codons are not stops.",
            "audit": audit,
            "pooled_L2_L3_L4": _block(y, call, pooled),
            "by_lineage": {lin: _block(y, call, lineage == lin) for lin in ("L1", "L2", "L3", "L4")},
        }
        print(drug, out[drug]["pooled_L2_L3_L4"], audit, flush=True)
    path = ROOT / "outputs" / "stage11" / "leaky_reference.json"
    path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
