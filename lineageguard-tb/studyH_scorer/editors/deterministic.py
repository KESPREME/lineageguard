"""E1, E2 and E3. E3 is the primary equal-information comparator D*.

Group 3 and unlisted blocks are not eligible for attenuation. Group 4 and
Group 5 blocks are. That is the pre-specified reading of "do not treat
Group 3 or unlisted variants as neutral": they are not shrunk merely for
being ungraded or uncertain.
"""

from __future__ import annotations

import numpy as np

from editors.contract import validate_and_apply


def _lineage_span(fractions: dict | None) -> float:
    if not fractions:
        return 0.0
    values = [float(value) for value in fractions.values() if value is not None]
    if len(values) < 2:
        return 0.0
    return max(values) - min(values)


def e3_points(row: dict, config: dict, *, group: str = "group45") -> float:
    if row.get("protected"):
        return float("-inf")
    grades = [str(grade) for grade in row.get("grade_after_rules", [])]
    if group == "group45":
        if not grades or any(grade not in {"4", "5"} for grade in grades):
            return float("-inf")
    else:
        if not grades or any(grade in {"1", "2", "4", "5"} for grade in grades):
            return float("-inf")
    points = max(config["grade_points"].get(grade, 0) for grade in grades)
    points += max(config["consequence_points"].get(kind, 0) for kind in row.get("consequences", ["other"]))
    blosum = row.get("blosum62_min")
    if blosum is not None and blosum >= config["blosum_conservative_at_least"]:
        points += config["blosum_conservative_points"]
    if blosum is not None and blosum <= config["blosum_disruptive_at_most"]:
        points += config["blosum_disruptive_points"]
    if _lineage_span(row.get("stratum_carrier_fraction")) >= config["lineage_difference_min"]:
        points += config["lineage_points"]
    return float(points)


def propose_e3(
    pack: list[dict],
    config: dict,
    *,
    threshold: float | None,
    multiplier: float | None,
    group3_threshold: float | None = None,
    group3_multiplier: float | None = None,
) -> list[dict]:
    edits = []
    for row in pack:
        if threshold is not None and multiplier is not None:
            points = e3_points(row, config, group="group45")
            if points >= threshold:
                edits.append(
                    {
                        "block_id": row["block_id"],
                        "scale": multiplier,
                        "evidence_ids": row.get("evidence_ids", []),
                        "points": points,
                    }
                )
        if group3_threshold is not None and group3_multiplier is not None:
            points = e3_points(row, config, group="group3")
            if points >= group3_threshold:
                edits.append(
                    {
                        "block_id": row["block_id"],
                        "scale": group3_multiplier,
                        "evidence_ids": row.get("evidence_ids", []),
                        "points": points,
                    }
                )
    return edits


def propose_e2(pack: list[dict], *, multiplier: float) -> list[dict]:
    """Grade-aware: attenuate Group 4/5 only. Unlisted and Group 3 stay at 1."""
    edits = []
    for row in pack:
        if row.get("protected"):
            continue
        grades = [str(grade) for grade in row.get("grade_after_rules", [])]
        if grades and all(grade in {"4", "5"} for grade in grades):
            edits.append(
                {
                    "block_id": row["block_id"],
                    "scale": multiplier,
                    "evidence_ids": row.get("evidence_ids", []),
                    "points": 1.0,
                }
            )
    return edits


def propose_e1(pack: list[dict], *, difference_min: float, multiplier: float) -> list[dict]:
    """Diagnostic: lineage-associated and not protected. Can include Group 3."""
    edits = []
    for row in pack:
        if row.get("protected"):
            continue
        if _lineage_span(row.get("stratum_carrier_fraction")) >= difference_min:
            edits.append(
                {
                    "block_id": row["block_id"],
                    "scale": multiplier,
                    "evidence_ids": ["lineage_span"],
                    "points": _lineage_span(row.get("stratum_carrier_fraction")),
                }
            )
    return edits


def edits_from_proposal(
    beta: np.ndarray,
    block_ids: list[str],
    protected_blocks: set[str],
    proposal: list[dict],
    X: np.ndarray,
    *,
    budget_b: int,
    kappa: float,
) -> dict:
    proposal = sorted(
        proposal,
        key=lambda item: (-float(item.get("points", 0.0)), str(item.get("block_id", ""))),
    )
    return validate_and_apply(
        beta,
        block_ids,
        protected_blocks,
        proposal,
        X,
        budget_b=budget_b,
        kappa=kappa,
    )
