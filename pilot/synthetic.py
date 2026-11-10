"""A full DEV-ONLY pass on a synthetic source fold.

Numbers from this module are not CRyPTIC results and are not a study outcome.
"""

from __future__ import annotations

import numpy as np

from eval.metrics import brier
from eval.planted import planted_dataset, selectivity
from editors.deterministic import edits_from_proposal, propose_e1, propose_e3
from features.pack import editor_pack, source_statistics, stratum_codes
from models.logistic import fit_logistic
from postprocess.apply import apply_p


def run_synthetic_pilot(seed: int = 20261110) -> dict:
    data = planted_dataset(n_per_lineage=120, seed=seed)
    X = data["X"]
    y = data["y"]
    beta, intercept = fit_logistic(X, y, C=1.0, l1_ratio=0.5, seed=seed)
    features = []
    for index, feature in enumerate(data["features"]):
        row = dict(feature)
        # The feature table stores one grade string. The pack groups them.
        row["grade_after_rules"] = feature["grade_after_rules"][0]
        row["consequence"] = feature["consequences"][0]
        row["gene"] = feature["feature_id"].split(":")[0]
        row["gene_class"] = "target"
        row["blosum62"] = None
        row["rrdr_codon_distance"] = None
        row["pocket_distance_angstrom"] = None
        row["carriers"] = int(X[:, index].sum())
        features.append(row)
    import pandas as pd

    feature_frame = pd.DataFrame(features)
    stats = source_statistics(X, y, data["lineage"], beta, feature_frame)
    pack = editor_pack(feature_frame, stats)
    # Attach stratum fractions already inside the pack via source_statistics.
    config = {
        "grade_points": {"4": 2, "5": 2, "3": 0, "unlisted": 0},
        "consequence_points": {
            "synonymous": 2,
            "intergenic": 1,
            "missense": 0,
            "promoter": 0,
            "nonsense": -2,
            "frameshift": -2,
        },
        "blosum_conservative_at_least": 1,
        "blosum_conservative_points": 1,
        "blosum_disruptive_at_most": -1,
        "blosum_disruptive_points": -1,
        "lineage_difference_min": 0.2,
        "lineage_points": 2,
    }
    block_ids = [feature["block_id"] for feature in data["features"]]
    protected = {feature["block_id"] for feature in data["features"] if feature["protected"]}
    e3 = edits_from_proposal(
        beta, block_ids, protected, propose_e3(pack, config, threshold=2, multiplier=0.0), X,
        budget_b=10, kappa=1.0,
    )
    e1 = edits_from_proposal(
        beta, block_ids, protected, propose_e1(pack, difference_min=0.2, multiplier=0.0), X,
        budget_b=10, kappa=1.0,
    )

    def flags(result: dict) -> set[str]:
        return {edit["block_id"] for edit in result["accepted"] if edit.get("scale", 1) != 1}

    e3_flags = flags(e3)
    e1_flags = flags(e1)
    role = {feature["block_id"]: feature["role"] for feature in data["features"]}
    def count(flagged: set[str], wanted: str) -> int:
        return sum(1 for block in flagged if role[block] == wanted)

    e3_score = selectivity(count(e3_flags, "neutral_proxy"), 1, count(e3_flags, "genuine_lineage_specific"), 1)
    e1_score = selectivity(count(e1_flags, "neutral_proxy"), 1, count(e1_flags, "genuine_lineage_specific"), 1)
    p0 = apply_p(X, y, beta)
    p3 = apply_p(X, y, e3["beta"])
    unedited_brier = brier(y, p0["probability"])
    delta = max(0.005, 0.05 * unedited_brier)
    return {
        "label": "DEV-ONLY",
        "not_a_study_result": True,
        "data": "synthetic_planted",
        "stratum_codes": stratum_codes(data["lineage"]),
        "unedited_brier": unedited_brier,
        "e3_brier": brier(y, p3["probability"]),
        "delta_mei": delta,
        "e3_edited_blocks": sorted(e3_flags),
        "e1_edited_blocks": sorted(e1_flags),
        "e3_selectivity": e3_score,
        "e1_selectivity": e1_score,
        "mean_probability_after_p": p0["mean_probability"],
        "prevalence": p0["prevalence"],
        "intercept_unedited": intercept,
    }
