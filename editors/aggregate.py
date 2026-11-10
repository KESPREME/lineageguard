"""Median of LLM multipliers, then deterministic budget clipping."""

from __future__ import annotations

from collections import Counter, defaultdict

from editors.contract import SCALES


def median_scale(scales: list[float]) -> float:
    ordered = sorted(float(scale) for scale in scales)
    if not ordered:
        return 1.0
    mid = len(ordered) // 2
    if len(ordered) % 2 == 1:
        return ordered[mid]
    # Even count: the two central values. The larger multiplier is the
    # more conservative attenuation.
    return max(ordered[mid - 1], ordered[mid])


def aggregate_runs(runs: list[list[dict]]) -> list[dict]:
    """Per block, the median multiplier. Ties in an even sample take the larger one."""
    by_block: dict[str, list[float]] = defaultdict(list)
    evidence: dict[str, list[str]] = defaultdict(list)
    for edits in runs:
        seen = set()
        for edit in edits:
            block = str(edit["block_id"])
            if edit.get("abstain"):
                by_block[block].append(1.0)
            else:
                by_block[block].append(float(edit.get("scale", 1.0)))
            evidence[block].extend(edit.get("evidence_ids") or [])
            seen.add(block)
        # A run that omits a block leaves it unchanged.
        # Omitted blocks are not added here; only blocks mentioned by someone.
        _ = seen
    aggregated = []
    for block, scales in sorted(by_block.items()):
        scale = median_scale(scales)
        if scale not in SCALES:
            scale = min(SCALES, key=lambda item: abs(item - scale))
        counts = Counter(scales)
        aggregated.append(
            {
                "block_id": block,
                "scale": scale,
                "agreement": counts[scale],
                "n_runs": len(scales),
                "evidence_ids": sorted(set(evidence[block])),
            }
        )
    return aggregated


def budget_clip(edits: list[dict], beta_abs_by_block: dict[str, float], *, budget_b: int) -> list[dict]:
    """Keep the B edits with the largest agreement, then the smallest |change|.

    |change| is |beta| * (1 - scale). The order is fully determined by those
    keys and then by block_id.
    """
    changing = [edit for edit in edits if edit.get("scale", 1.0) != 1.0 and not edit.get("abstain")]
    changing_ids = {id(edit) for edit in changing}
    unchanged = [edit for edit in edits if id(edit) not in changing_ids]
    def sort_key(edit: dict) -> tuple:
        scale = float(edit["scale"])
        magnitude = beta_abs_by_block.get(edit["block_id"], 0.0) * (1.0 - scale)
        return (-int(edit.get("agreement", 0)), magnitude, edit["block_id"])

    changing = sorted(changing, key=sort_key)
    kept = changing[:budget_b]
    dropped = changing[budget_b:]
    for edit in dropped:
        edit = dict(edit)
        edit["scale"] = 1.0
        edit["clipped"] = True
        unchanged.append(edit)
    return kept + unchanged
