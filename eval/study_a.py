"""Study A descriptive aggregates. The output has no per-isolate fields."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

from eval.bootstrap import _resample_indices, macro_lineage_bootstrap
from eval.metrics import sensitivity_specificity

FORBIDDEN_OUTPUT = ("UNIQUEID", "BINARY_PHENOTYPE", "MIC", "ISOLATENO", "SUBJID")


def assert_aggregate_only(payload: dict) -> None:
    text = json.dumps(payload)
    for needle in FORBIDDEN_OUTPUT:
        if needle in text:
            raise ValueError(f"Aggregate output contains {needle}.")
    _reject_long_vectors(payload)


def _reject_long_vectors(value: object) -> None:
    if isinstance(value, dict):
        for item in value.values():
            _reject_long_vectors(item)
    elif isinstance(value, list):
        if len(value) > 8:
            raise ValueError("Aggregate output contains a long list.")
        for item in value:
            _reject_long_vectors(item)


def _y(value: object) -> int:
    if value == "R" or value == 1:
        return 1
    if value == "S" or value == 0:
        return 0
    raise ValueError("A sealed label is neither R nor S.")


def _safety(
    y: np.ndarray,
    reference: np.ndarray,
    candidate: np.ndarray,
    blocks: np.ndarray,
    threshold_reference: float,
    threshold_candidate: float,
    *,
    n_replicates: int,
    seed: int,
    m_se: float,
    m_sp: float,
) -> dict:
    rng = np.random.default_rng(seed)
    delta_se = np.empty(n_replicates, dtype=float)
    delta_sp = np.empty(n_replicates, dtype=float)
    for index in range(n_replicates):
        rows = _resample_indices(blocks, rng)
        candidate_rate = sensitivity_specificity(y[rows], candidate[rows], threshold_candidate)
        reference_rate = sensitivity_specificity(y[rows], reference[rows], threshold_reference)
        delta_se[index] = candidate_rate["sensitivity"] - reference_rate["sensitivity"]
        delta_sp[index] = candidate_rate["specificity"] - reference_rate["specificity"]
    point_candidate = sensitivity_specificity(y, candidate, threshold_candidate)
    point_reference = sensitivity_specificity(y, reference, threshold_reference)
    se_point = point_candidate["sensitivity"] - point_reference["sensitivity"]
    sp_point = point_candidate["specificity"] - point_reference["specificity"]
    se_lower = float(np.quantile(delta_se, 0.05))
    sp_lower = float(np.quantile(delta_sp, 0.05))
    return {
        "delta_se": float(se_point),
        "delta_se_lower95": se_lower,
        "delta_sp": float(sp_point),
        "delta_sp_lower95": sp_lower,
        "passes": bool(se_lower > -m_se and sp_lower > -m_sp),
    }


def descriptive_study_a(
    labels: pd.DataFrame,
    predictions: list[dict],
    *,
    drug: str,
    delta: float,
    m_se: float,
    m_sp: float,
    hypothesis_tested: bool,
    min_resistant: int = 203,
    n_replicates: int = 2000,
    seed: int = 20261110,
) -> dict:
    """θ, TOST and safety co-primaries. Confirmatory lineages need min_resistant and are not L1."""
    needed = {"UNIQUEID", "BINARY_PHENOTYPE", "block_id", "LINEAGE_CODE"}
    missing = needed.difference(labels.columns)
    if missing:
        raise ValueError("Sealed labels are missing a required column.")
    by_id: dict[str, tuple[int, str, str]] = {}
    resistant: dict[str, int] = {}
    for row in labels.itertuples(index=False):
        lineage = str(row.LINEAGE_CODE)
        phenotype = _y(row.BINARY_PHENOTYPE)
        by_id[str(row.UNIQUEID)] = (phenotype, str(row.block_id), lineage)
        if phenotype == 1:
            resistant[lineage] = resistant.get(lineage, 0) + 1
    grouped: dict[str, dict[str, list]] = {}
    matched = 0
    for item in predictions:
        found = by_id.get(str(item["id"]))
        if found is None:
            raise ValueError("A prediction did not match a sealed label.")
        phenotype, block, lineage = found
        bucket = grouped.setdefault(
            lineage, {"y": [], "reference": [], "candidate": [], "blocks": [], "thresholds": []}
        )
        bucket["y"].append(phenotype)
        bucket["reference"].append(float(item["p_reference"]))
        bucket["candidate"].append(float(item["p_candidate"]))
        bucket["blocks"].append(block)
        bucket["thresholds"].append(
            (float(item["threshold_reference"]), float(item["threshold_candidate"]))
        )
        matched += 1
    if matched != len(predictions):
        raise ValueError("Prediction rows were not all matched.")
    confirmatory = sorted(
        name for name, count in resistant.items() if name != "L1" and count >= min_resistant and name in grouped
    )
    descriptive = sorted(name for name in grouped if name not in confirmatory)
    by_lineage = {}
    safety = []
    for name in confirmatory:
        bucket = grouped[name]
        y = np.asarray(bucket["y"], dtype=int)
        reference = np.asarray(bucket["reference"], dtype=float)
        candidate = np.asarray(bucket["candidate"], dtype=float)
        blocks = np.asarray(bucket["blocks"])
        thresholds = set(bucket["thresholds"])
        if len(thresholds) != 1:
            raise ValueError("A lineage has more than one locked threshold.")
        threshold_reference, threshold_candidate = next(iter(thresholds))
        by_lineage[name] = {
            "y": y,
            "reference": reference,
            "candidate": candidate,
            "blocks": blocks,
        }
        row = _safety(
            y,
            reference,
            candidate,
            blocks,
            threshold_reference,
            threshold_candidate,
            n_replicates=n_replicates,
            seed=seed,
            m_se=m_se,
            m_sp=m_sp,
        )
        row["lineage"] = name
        safety.append(row)
    if by_lineage:
        summary = macro_lineage_bootstrap(by_lineage, n_replicates=n_replicates, seed=seed)
        low, high = summary["ci90"]
        tost = bool(low > -delta and high < delta)
        theta = summary["theta"]
        per_lineage = summary["per_lineage"]
        ci90 = summary["ci90"]
        ci95 = summary["ci95"]
        p_value = summary["p_one_sided"]
    else:
        tost = None
        theta = None
        per_lineage = {}
        ci90 = None
        ci95 = None
        p_value = None
    payload = {
        "drug": drug,
        "label": "descriptive" if not hypothesis_tested else "confirmatory",
        "hypothesis_tested": bool(hypothesis_tested),
        "delta": delta,
        "m_se": m_se,
        "m_sp": m_sp,
        "min_resistant_isolates": min_resistant,
        "n_confirmatory_lineages": len(confirmatory),
        "confirmatory_lineages": confirmatory,
        "descriptive_lineages": descriptive,
        "fewer_than_two_confirmatory": len(confirmatory) < 2,
        "theta": theta,
        "per_lineage_theta": per_lineage,
        "ci90": ci90,
        "ci95": ci95,
        "p_one_sided": p_value,
        "tost": {"ci90": ci90, "delta": delta, "practically_equivalent": tost},
        "safety": safety,
        "safety_passes": bool(safety) and all(row["passes"] for row in safety),
        "n": matched,
        "per_isolate_written": False,
    }
    assert_aggregate_only(payload)
    return payload


def write_aggregate(path: Path, payload: dict) -> None:
    assert_aggregate_only(payload)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
