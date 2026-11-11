"""G0 ceiling on dev pseudo-targets. Does not read a sealed file.

Writes outputs/stage5/ceiling.json only after every eligible target is scored.
"""

from __future__ import annotations

import hashlib
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from eval.metrics import brier, brier_decomposition  # noqa: E402
from scripts.stage2_pilot import _predict_mode  # noqa: E402
from scripts.stage3_pilot import prepare_drug  # noqa: E402
from scripts.stage3_u3 import BLOCKS, _resistant_blocks, _split_layout  # noqa: E402
from stage5.ceiling import calibration_slope, cross_fit_ceiling  # noqa: E402

DELTA = 0.005
ELIGIBLE_CONSEQUENCES = {"missense", "nonsense", "frameshift", "inframe_indel", "start_loss", "promoter"}
GENES = {"RIF": {"rpoB"}, "INH": {"katG", "fabG1", "inhA", "ahpC"}}


def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _blocks_for(shared: dict) -> np.ndarray:
    source = shared["source"].set_index("UNIQUEID")
    ids = shared["built"]["sample_ids"]
    accessions = source.loc[ids, "run_accession"].astype(str).to_numpy()
    table = pd.read_csv(BLOCKS, sep="\t", dtype=str)
    by_acc = table.drop_duplicates("accession").set_index("accession")["block_12"].astype(str).to_dict()
    return np.array([by_acc.get(item, f"missing-{item}") for item in accessions], dtype=object)


def _addressable(X: np.ndarray, y: np.ndarray, features: pd.DataFrame, drug: str) -> dict:
    protected = features["protected"].to_numpy(dtype=bool)
    gene = features["gene"].astype(str).to_numpy()
    consequence = features["consequence"].astype(str).to_numpy()
    carries_protected = (X[:, protected].sum(axis=1) > 0) if protected.any() else np.zeros(len(y), dtype=bool)
    eligible_col = np.array(
        [
            (not flag) and gene_name in GENES[drug] and kind in ELIGIBLE_CONSEQUENCES
            for flag, gene_name, kind in zip(protected, gene, consequence)
        ]
    )
    carries_eligible = (X[:, eligible_col].sum(axis=1) > 0) if eligible_col.any() else np.zeros(len(y), dtype=bool)
    resistant_not_protected = (y == 1) & ~carries_protected
    n = int(resistant_not_protected.sum())
    n_addressable = int((resistant_not_protected & carries_eligible).sum())
    return {
        "n_R_notprot": n,
        "n_addressable": n_addressable,
        "addressable_share": None if n == 0 else n_addressable / n,
        "n_eligible_columns": int(eligible_col.sum()),
    }


def _one_target(shared, study_spec, drug, held_out, lineage_name, blocks) -> dict:
    y = shared["y"]
    lineage = shared["lineage"]
    val = np.flatnonzero(lineage == lineage_name)
    train = np.flatnonzero(lineage != lineage_name)
    X, features, beta, _pack = _split_layout(shared, train, lineage, y, f"ceiling {drug} {held_out} {lineage_name}")
    fit_kwargs = {
        "l1_ratio": float(study_spec["l1_ratio"]),
        "max_iter": int(study_spec["max_iter"]),
        "tol": float(study_spec["tol"]),
        "seed": int(study_spec["seed"]),
    }
    started = time.process_time()
    ceiling = cross_fit_ceiling(X[val], y[val], blocks[val], study_spec, fit_kwargs)
    elapsed = time.process_time() - started
    base = _predict_mode("source_intercept_mle", X[train], y[train], X[val], beta, beta, 0.0)
    scored = np.isfinite(ceiling["probability"])
    b0_all = brier(y[val], base)
    murphy = brier_decomposition(y[val], base)
    slope = calibration_slope(y[val], base)
    if scored.any():
        b0_matched = brier(y[val][scored], base[scored])
        ceiling_brier = brier(y[val][scored], ceiling["probability"][scored])
        gain = b0_matched - ceiling_brier
    else:
        b0_matched = None
        ceiling_brier = None
        gain = None
    return {
        "drug": drug,
        "fold": f"fold_{held_out}",
        "lineage": lineage_name,
        "n": int(len(val)),
        "n_features": int(X.shape[1]),
        "b0_brier": b0_all,
        "b0_brier_on_scored_rows": b0_matched,
        "ceiling_brier": ceiling_brier,
        "gain": gain,
        "scored_rows": ceiling["scored_rows"],
        "unscored_rows": ceiling["unscored_rows"],
        "folds": ceiling["folds"],
        "reliability": murphy["reliability"],
        "calibration_slope": slope if slope is not None else "UNKNOWN",
        "calibration_in_the_large": murphy["calibration_in_the_large"],
        "addressable": _addressable(X[val], y[val], features, drug),
        "process_seconds": elapsed,
    }


def _median(values: list[float]) -> float | None:
    if not values:
        return None
    return float(np.median(np.asarray(values, dtype=float)))


def main() -> None:
    spec = yaml.safe_load((ROOT / "config" / "studyC_exploration.yaml").read_text(encoding="utf-8"))["ceiling"]
    study = yaml.safe_load((ROOT / "config" / "study.yaml").read_text(encoding="utf-8"))
    block_table = pd.read_csv(BLOCKS, sep="\t", dtype=str)
    rows = []
    for drug in ("RIF", "INH"):
        for held_out in ("L4", "L2", "L3"):
            print("prepare", drug, held_out, flush=True)
            shared = prepare_drug(drug, held_out, study)
            counts = _resistant_blocks(shared["source"], block_table)
            eligible = sorted(
                lineage
                for lineage, row in counts["by_lineage"].items()
                if row["resistant_12snp_blocks"] >= 100 and lineage != held_out
            )
            blocks = _blocks_for(shared)
            print(drug, held_out, "eligible", eligible, flush=True)
            for lineage_name in eligible:
                print("target", drug, held_out, lineage_name, flush=True)
                rows.append(_one_target(shared, spec, drug, held_out, lineage_name, blocks))
                print(
                    "done",
                    drug,
                    held_out,
                    lineage_name,
                    "gain",
                    rows[-1]["gain"],
                    "seconds",
                    round(rows[-1]["process_seconds"], 1),
                    flush=True,
                )
    by_drug = {}
    for drug in ("RIF", "INH"):
        gains = [row["gain"] for row in rows if row["drug"] == drug and row["gain"] is not None]
        median = _median(gains)
        shares = [
            row["addressable"]["addressable_share"]
            for row in rows
            if row["drug"] == drug and row["addressable"]["addressable_share"] is not None
        ]
        by_drug[drug] = {
            "n_pseudo_targets": len(gains),
            "median_gain": median,
            "delta": DELTA,
            "G0_pass": bool(median is not None and median >= DELTA),
            "median_addressable_share": _median(shares),
            "median_reliability": _median([row["reliability"] for row in rows if row["drug"] == drug]),
        }
    report = {
        "label": "DEV-ONLY ceiling diagnostic. Not a method result.",
        "sealed_files_opened": False,
        "training_cutoff": "UNVERIFIED",
        "plan_commit": "4d814d57785c9dbe6f6cd8dfc238f23d77f8dd97",
        "plan_tag": "studyC-explore-plan",
        "spec_sha256": _sha(ROOT / "config" / "studyC_exploration.yaml"),
        "G0_rule": "median gain >= 0.005",
        "drugs": by_drug,
        "rows": rows,
    }
    path = ROOT / "outputs" / "stage5" / "ceiling.json"
    path.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print("WROTE", path, flush=True)
    print("CEILING_EXIT:0", flush=True)


if __name__ == "__main__":
    main()
