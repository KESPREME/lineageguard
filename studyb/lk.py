"""L_k sees support counts only. It does not see an isolate row."""

from __future__ import annotations


ISOLATE_KEYS = ("uniqueid", "UNIQUEID", "accession", "run_accession", "isolate", "row_index")


def support_count_pack(block_ids: list[str], present: list[list[int]], y_support: list[int]) -> list[dict]:
    """present[i] is the list of support-row indices where block i is carried.

    Only counts are returned.
    """
    rows = []
    for block, carriers in zip(block_ids, present):
        resistant = sum(int(y_support[index]) for index in carriers)
        rows.append(
            {
                "block_id": str(block),
                "support_carriers": len(carriers),
                "support_resistant": resistant,
                "support_susceptible": len(carriers) - resistant,
            }
        )
    return rows


def assert_no_isolate_rows(pack: list[dict]) -> None:
    for row in pack:
        for key in row:
            if key in ISOLATE_KEYS or "unique" in key.lower():
                raise RuntimeError(f"L_k pack contains an isolate field: {key}")
        for value in row.values():
            if isinstance(value, (list, dict)) and value:
                raise RuntimeError("L_k pack rows are counts, not nested isolate records.")
