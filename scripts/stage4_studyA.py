"""Study A descriptive tables from the committed Stage 3 JSON. No pilot is re-run.

The beam at B≤20 is a separate script and is not part of this file.
"""

from __future__ import annotations

import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
import sys

sys.path.insert(0, str(ROOT))

from core.hashing import sha256_file  # noqa: E402
from core.timeutil import now_stamps  # noqa: E402

PILOTS = {
    "fold_L2": ROOT / "outputs" / "stage3" / "pilot_fold_L2.json",
    "fold_L3": ROOT / "outputs" / "stage3" / "pilot_fold_L3.json",
    "fold_L4": ROOT / "outputs" / "stage3" / "pilot_fold_L4.json",
}
VETO = ROOT / "outputs" / "stage3" / "veto.json"
BOOT = {
    "fold_L4": ROOT / "outputs" / "stage3" / "bootstrap_fold_L4.json",
    "fold_L2": ROOT / "outputs" / "stage3" / "bootstrap_fold_L2.json",
    "fold_L3": ROOT / "outputs" / "stage3" / "bootstrap_fold_L3.json",
}


def _winning(paths: list[dict]) -> dict:
    best = None
    best_gain = None
    for path in paths:
        gain = float(path["at_budget"]["20"]["delta_brier"])
        if best_gain is None or gain > best_gain:
            best = path
            best_gain = gain
    return best


def _path_table(path: dict) -> dict:
    steps = path["steps"]
    rows = []
    previous = 0.0
    negative_gain = 0.0
    total_gain = 0.0
    for step in steps:
        if step["edits"] == 0:
            continue
        incremental = float(step["delta_brier"]) - previous
        previous = float(step["delta_brier"])
        total_gain += incremental
        if step.get("beta_sign") == "negative":
            negative_gain += incremental
        rows.append(
            {
                "step": step["edits"],
                "block": step["block"],
                "grade_class": step.get("grade_class"),
                "grade_class_field": "pilot JSON grade_class, which is grade-based and can label an all-synonymous block group3_unlisted_or_pooled",
                "consequence": step.get("consequence"),
                "beta_sign": step.get("beta_sign"),
                "beta_sum": step.get("beta_sum"),
                "scale": step.get("scale"),
                "delta_brier": step.get("delta_brier"),
                "incremental_delta_brier": incremental,
                "carriers": step.get("carriers"),
            }
        )
    return {
        "kappa": path["kappa"],
        "steps": rows,
        "fraction_of_gain_from_negative_beta": None if total_gain == 0 else negative_gain / total_gain,
    }


def _kappa_grid(paths: list[dict]) -> list[dict]:
    rows = []
    for path in paths:
        rows.append(
            {
                "kappa": path["kappa"],
                "delta_brier_B5": path["at_budget"]["5"]["delta_brier"],
                "delta_brier_B10": path["at_budget"]["10"]["delta_brier"],
                "delta_brier_B20": path["at_budget"]["20"]["delta_brier"],
            }
        )
    return rows


def main() -> None:
    veto = json.loads(VETO.read_text(encoding="utf-8"))
    pilots = {name: json.loads(path.read_text(encoding="utf-8")) for name, path in PILOTS.items()}
    rows = []
    for drug, block in veto["drugs"].items():
        for item in block["per_target"]:
            if item["space"] != "common" or not item["eligible"]:
                continue
            rows.append(dict(item))
    diagnostics = {}
    inh_l1 = None
    for fold, pilot in pilots.items():
        diagnostics[fold] = {}
        for drug, drug_block in pilot["drugs"].items():
            primary = drug_block["primary"]
            targets = []
            for target in primary["pseudo_targets"]:
                common = target["oracle"]["common"]
                beam = target.get("beam_b_at_most_5_kappa_0_5_common_space")
                greedy_b5 = None
                for path in common:
                    if path["kappa"] == 0.5:
                        greedy_b5 = path["at_budget"]["5"]["delta_brier"]
                record = {
                    "lineage": target["pseudo_target"][0],
                    "n": target["n"],
                    "b0_brier": target["b0_brier"],
                    "e3_brier": target["e3_brier"],
                    "e3_minus_b0": target["e3_minus_b0_brier"],
                    "uniform_shrink": target["uniform_shrink"],
                    "kappa_grid_common": _kappa_grid(common),
                    "greedy_B5_kappa_0.5": greedy_b5,
                    "beam_B_at_most_5_kappa_0.5": None if beam is None else beam.get("best_delta"),
                    "editable_stratum_brier_b0": target["editable_stratum_brier_b0"],
                    "murphy": target["murphy"],
                    "citl_field": "calibration_in_the_large in the murphy block; a calibration slope was not stored and is not recomputed",
                }
                targets.append(record)
                if fold == "fold_L4" and drug == "INH" and target["pseudo_target"][0] == "L1":
                    winning = _winning(common)
                    inh_l1 = _path_table(winning)
                    inh_l1["note"] = (
                        "non-confirmatory pseudo-target. If the gain is mainly from negative-beta steps, "
                        "describe it as calibration-like, not as knowledge-driven editing."
                    )
            diagnostics[fold][drug] = {
                "e3_selected": primary["E3"]["selected"],
                "e3_rank_among_r1": primary["e3_rank_among_r1"],
                "nested_e3": primary["nested_e3"],
                "identity_mean_brier": primary["identity_mean_brier"],
                "jaccard": primary["E3"].get("jaccard"),
                "sensitivity_l1_inclusive_median_note": drug_block.get("sensitivity_l1_inclusive", {}).get("label") if isinstance(drug_block.get("sensitivity_l1_inclusive"), dict) else drug_block.get("sensitivity_l1_inclusive"),
                "sensitivity_5snp": drug_block.get("sensitivity_5snp_lineage_set"),
                "pseudo_targets": targets,
            }
    missing = {}
    for fold, path in BOOT.items():
        if not path.is_file():
            missing[fold] = None
            continue
        boot = json.loads(path.read_text(encoding="utf-8"))
        missing[fold] = {
            drug: [
                {
                    "pseudo_target": row["pseudo_target"],
                    "snp_12_drop_absent": row["bootstrap"].get("snp_12_drop_absent"),
                }
                for row in block["bootstrap"]
            ]
            for drug, block in boot["drugs"].items()
        }
    report = {
        "stamps": now_stamps(),
        "label": "DEV-ONLY, descriptive",
        "sealed_files_opened": False,
        "low_room_sub_rule": "not applicable: hypothesis vetoed",
        "source_sha256": {name: sha256_file(path) for name, path in {**PILOTS, "veto": VETO}.items()},
        "veto_rows_common_eligible": rows,
        "ap4": {drug: block["ap4"] for drug, block in veto["drugs"].items()},
        "room_pooled_bootstrap": {drug: block["room_pooled_bootstrap"] for drug, block in veto["drugs"].items()},
        "room_note": "The room field hypothesis_still_tested true is the low-room sub-rule. It does not override AP-4. Both drugs remain not tested.",
        "diagnostics_from_committed_pilots": diagnostics,
        "inh_l1_fold_L4_greedy_path": inh_l1,
        "missing_run_drop": missing,
        "beam_b_at_most_20": "not in this file; scripts/stage4_beam.py writes it after freeze1-rc2",
    }
    out = ROOT / "outputs" / "stage4" / "studyA_descriptive.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(out)


if __name__ == "__main__":
    main()
