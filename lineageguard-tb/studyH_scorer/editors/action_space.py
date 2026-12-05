"""One action space for every editor, the oracle, and the validator.

Group 4/5 and silent blocks may be attenuated, including to zero.
Group 3, unlisted, and pooled non-silent blocks may be attenuated to 0.75 or
0.5 and may not be set to zero. Protected blocks stay at 1.
"""

from __future__ import annotations

GROUP45_OR_SILENT = (1.0, 0.75, 0.5, 0.0)
GROUP3_UNLISTED_POOLED = (1.0, 0.75, 0.5)
PROTECTED = (1.0,)


def _grades(row: dict) -> list[str]:
    return [str(grade) for grade in row.get("grade_after_rules", [])]


def _consequences(row: dict) -> list[str]:
    return [str(kind) for kind in row.get("consequences", [])]


class ActionSpace:
    def __init__(self, *, legacy_group45_only: bool = False):
        """``legacy_group45_only`` is the Stage 2 E3 space, used only to report the oracle both ways."""
        self.legacy_group45_only = legacy_group45_only

    def block_class(self, row: dict) -> str:
        if row.get("protected"):
            return "protected"
        grades = _grades(row)
        consequences = _consequences(row)
        silent = bool(consequences) and all(kind == "synonymous" for kind in consequences)
        if grades and all(grade in {"4", "5"} for grade in grades):
            return "group45_or_silent"
        if silent:
            return "group45_or_silent"
        return "group3_unlisted_or_pooled"

    def allowed(self, row: dict) -> tuple[float, ...]:
        kind = self.block_class(row)
        if kind == "protected":
            return PROTECTED
        if kind == "group45_or_silent":
            return GROUP45_OR_SILENT
        if self.legacy_group45_only:
            return PROTECTED
        return GROUP3_UNLISTED_POOLED

    def attenuation_scales(self, row: dict) -> tuple[float, ...]:
        return tuple(scale for scale in self.allowed(row) if scale != 1.0)

    def by_block(self, pack: list[dict]) -> dict[str, tuple[float, ...]]:
        return {str(row["block_id"]): self.allowed(row) for row in pack}


def same_accepted_pairs(left: list[dict], right: list[dict]) -> bool:
    def pairs(edits: list[dict]) -> set[tuple[str, float]]:
        return {
            (str(edit["block_id"]), float(edit["scale"]))
            for edit in edits
            if edit.get("scale", 1.0) != 1.0 and not edit.get("abstain")
        }

    return pairs(left) == pairs(right)
