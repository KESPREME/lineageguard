"""Additional grading rules used for protection and the rule predictor.

Listed catalogue grades are kept. Rules below apply only when the variant
is absent from the graded list (unlisted), except the isolate-level ahpC
aggregate, which is computed separately.

Silent unlisted variants become Group 4, matching the 3rd edition worked
example for an unlisted synonymous rpoB change. They are not left in the
unlisted bin, and they are not called Group 3.
"""

from __future__ import annotations

from features.consequence import is_nonsilent

RRDR = (426, 452)
KATG_LOF = {"nonsense", "frameshift", "start_loss"}


def grade_after_rules(
    *,
    drug: str,
    gene: str,
    catalogue_grade: str | None,
    consequence: str,
    amino_acid_number: float | None,
    indel_length: float | None = None,
    large_deletion_nt: int = 9,
) -> tuple[str, str]:
    if catalogue_grade in {"1", "2", "3", "4", "5"}:
        return catalogue_grade, "catalogue_list"
    if consequence == "synonymous":
        return "4", "unlisted_silent_to_group4"
    if (
        drug == "RIF"
        and gene == "rpoB"
        and is_nonsilent(consequence)
        and amino_acid_number is not None
        and RRDR[0] <= int(amino_acid_number) <= RRDR[1]
    ):
        return "2", "unlisted_rrdr_nonsilent_to_group2"
    if drug == "INH" and gene == "katG" and consequence in KATG_LOF:
        return "2", "unlisted_katg_lof_to_group2"
    if (
        drug == "INH"
        and gene == "katG"
        and consequence == "inframe_indel"
        and indel_length is not None
        and abs(float(indel_length)) >= large_deletion_nt
    ):
        return "2", "unlisted_katg_large_deletion_to_group2"
    return "unlisted", "no_rule"


def is_protected_grade(grade: str) -> bool:
    return grade in {"1", "2"}
