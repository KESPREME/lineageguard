"""Leaky WHO v2 reference rates for Study F. Not a model feature and not a fit."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import yaml

from scripts.studyf_run import _calls, _cohort, _leaky_keys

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
        frame = _calls(cohort, plan["genes"][drug])
        keys = _leaky_keys(drug, WHO[drug])
        call = np.zeros(len(cohort), dtype=bool)
        if keys and not frame.empty:
            pairs = list(zip(frame["gene"], frame["mutation"], strict=True))
            rows = [int(row) for row, pair in zip(frame["row"], pairs, strict=True) if pair in keys]
            if rows:
                call[np.asarray(rows, dtype=int)] = True
        pooled = np.isin(lineage, ["L2", "L3", "L4"])
        out[drug] = {
            "leaky_keys": len(keys),
            "label": "leaky_who_v2_grade_1_or_2",
            "note": "Reference only. Not a model feature. Matched on cryptic gene and cryptic mutation for reconstructed second-edition grades 1 and 2.",
            "pooled_L2_L3_L4": _block(y, call, pooled),
            "by_lineage": {lin: _block(y, call, lineage == lin) for lin in ("L1", "L2", "L3", "L4")},
        }
    path = ROOT / "outputs" / "stage11" / "leaky_reference.json"
    path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
