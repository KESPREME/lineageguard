"""Parse WHO 3rd edition Web Annex B into a grade table.

Lineage-count columns are not copied into the editor pack.
"""

from __future__ import annotations

import re
from pathlib import Path

import pandas as pd

from features.whitelist import ALLOWED_WHO_COLUMNS, assert_names_allowed

_AA3 = {
    "Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C",
    "Gln": "Q", "Glu": "E", "Gly": "G", "His": "H", "Ile": "I",
    "Leu": "L", "Lys": "K", "Met": "M", "Phe": "F", "Pro": "P",
    "Ser": "S", "Thr": "T", "Trp": "W", "Tyr": "Y", "Val": "V",
    "Ter": "*",
}
_PROTEIN = re.compile(
    r"^(?P<gene>[A-Za-z0-9]+)_p\.(?P<ref>[A-Z][a-z]{2})(?P<pos>\d+)(?P<alt>[A-Z][a-z]{2}|\*)$"
)
_NUC = re.compile(
    r"^(?P<gene>[A-Za-z0-9]+)_c\.(?P<pos>-?\d+)(?P<ref>[ACGT])>(?P<alt>[ACGT])$"
)
_GROUP = re.compile(r"^([1-5])\)")
_FROM = re.compile(r"from ([1-5])\)")

DRUG_NAMES = {"RIF": "Rifampicin", "INH": "Isoniazid"}


def parse_group(value: object) -> str | None:
    if value is None:
        return None
    match = _GROUP.match(str(value).strip())
    return match.group(1) if match else None


def second_edition_grade(final_grade: str | None, change: object) -> str | None:
    """Recover a 2nd-edition group only when the 3rd-edition file states it.

    'New ...' means the variant was not in the 2nd edition (unlisted there).
    Ambiguous change text returns None, which the caller must keep as UNKNOWN.
    """
    text = "" if change is None else str(change).strip()
    if text == "No change":
        return final_grade
    if text.startswith("New "):
        return "unlisted"
    match = _FROM.search(text)
    if match:
        return match.group(1)
    return None


def canonical_cryptic_key(variant: str) -> tuple[str, str] | None:
    """Map a WHO variant string onto a CRyPTIC MUTATION key, when the forms match."""
    protein = _PROTEIN.match(str(variant))
    if protein:
        ref = _AA3.get(protein.group("ref"))
        alt = "*" if protein.group("alt") == "*" else _AA3.get(protein.group("alt"))
        if ref and alt:
            return protein.group("gene"), f"{ref}{int(protein.group('pos'))}{alt}"
        return None
    nucleotide = _NUC.match(str(variant))
    if nucleotide:
        # CRyPTIC writes the reference base, then the position, then the
        # alternate: t-7c, not a hardcoded leading c.
        token = (
            f"{nucleotide.group('ref').lower()}"
            f"{nucleotide.group('pos')}"
            f"{nucleotide.group('alt').lower()}"
        )
        return nucleotide.group("gene"), token
    return None


def load_graded_list(path: Path, *, drugs: tuple[str, ...] = ("RIF", "INH")) -> pd.DataFrame:
    import python_calamine

    workbook = python_calamine.CalamineWorkbook.from_path(str(path))
    rows = workbook.get_sheet_by_name("Graded_Mutation_List").to_python()
    header_index = next(i for i, row in enumerate(rows) if row and row[0] == "drug")
    header = rows[header_index]
    # The sheet repeats column names across the ALL and WHO blocks.
    # Positions used here were read from this file on 2026-11-10.
    # Indices were read from this workbook on 2026-11-10. Only whitelist columns
    # are copied. Lineage counts and SOLO statistics are not.
    wanted = {
        "drug": 0,
        "gene": 1,
        "variant": 2,
        "tier": 5,
        "effect": 6,
        "genomic_position": 7,
        "initial_grade": 65,
        "final_grade": 68,
        "change_vs_2nd": 70,
    }
    used_headers = [
        header[index]
        for index in (
            wanted["drug"],
            wanted["gene"],
            wanted["variant"],
            wanted["tier"],
            wanted["effect"],
            wanted["genomic_position"],
            wanted["final_grade"],
            wanted["change_vs_2nd"],
        )
    ]
    assert_names_allowed(used_headers, where="WHO columns copied into the catalogue table")
    for name in used_headers:
        if name not in ALLOWED_WHO_COLUMNS:
            raise ValueError(f"WHO column {name!r} is not on the pack whitelist.")
    records = []
    names = {DRUG_NAMES[drug] for drug in drugs}
    for row in rows[header_index + 1 :]:
        if not row or row[0] not in names:
            continue
        drug = "RIF" if row[0] == "Rifampicin" else "INH"
        final = parse_group(row[wanted["final_grade"]])
        change = row[wanted["change_vs_2nd"]] if len(row) > wanted["change_vs_2nd"] else None
        key = canonical_cryptic_key(row[wanted["variant"]])
        records.append(
            {
                "drug": drug,
                "gene": row[wanted["gene"]],
                "who_variant": row[wanted["variant"]],
                "tier": row[wanted["tier"]],
                "effect": row[wanted["effect"]],
                "genomic_position": row[wanted["genomic_position"]],
                "grade_3rd": final,
                "grade_2nd_reconstructed": second_edition_grade(final, change),
                "change_vs_2nd": change,
                "cryptic_gene": None if key is None else key[0],
                "cryptic_mutation": None if key is None else key[1],
                "header_check": header[wanted["final_grade"]],
            }
        )
    frame = pd.DataFrame.from_records(records)
    if frame.empty:
        return frame
    if not frame["header_check"].eq("FINAL CONFIDENCE GRADING").all():
        raise ValueError("WHO graded-list column 68 is not FINAL CONFIDENCE GRADING.")
    return frame.drop(columns=["header_check"])


def load_graded_list_named(path: Path, name_to_code: dict[str, str]) -> pd.DataFrame:
    """Same columns as ``load_graded_list``, for WHO drug names other than the default pair.

    ``load_graded_list`` is unchanged. A workbook drug cell is kept only when it
    is a key of ``name_to_code``. The short code is the value.
    """
    import python_calamine

    workbook = python_calamine.CalamineWorkbook.from_path(str(path))
    rows = workbook.get_sheet_by_name("Graded_Mutation_List").to_python()
    header_index = next(i for i, row in enumerate(rows) if row and row[0] == "drug")
    header = rows[header_index]
    wanted = {
        "drug": 0,
        "gene": 1,
        "variant": 2,
        "tier": 5,
        "effect": 6,
        "genomic_position": 7,
        "final_grade": 68,
        "change_vs_2nd": 70,
    }
    if "FINAL CONFIDENCE GRADING" not in str(header[wanted["final_grade"]]):
        raise ValueError(f"WHO final-grade header changed: {header[wanted['final_grade']]!r}")
    records = []
    for row in rows[header_index + 1 :]:
        if not row or row[0] not in name_to_code:
            continue
        final = parse_group(row[wanted["final_grade"]])
        change = row[wanted["change_vs_2nd"]] if len(row) > wanted["change_vs_2nd"] else None
        key = canonical_cryptic_key(row[wanted["variant"]])
        records.append(
            {
                "drug": name_to_code[row[0]],
                "gene": row[wanted["gene"]],
                "who_variant": row[wanted["variant"]],
                "tier": row[wanted["tier"]],
                "effect": row[wanted["effect"]],
                "genomic_position": row[wanted["genomic_position"]],
                "grade_3rd": final,
                "grade_2nd_reconstructed": second_edition_grade(final, change),
                "change_vs_2nd": change,
                "cryptic_gene": None if key is None else key[0],
                "cryptic_mutation": None if key is None else key[1],
            }
        )
    return pd.DataFrame.from_records(records)


def grade_lookup(frame: pd.DataFrame) -> dict[tuple[str, str, str], dict]:
    """Key (drug, gene, cryptic mutation) -> grade fields. First row wins."""
    lookup: dict[tuple[str, str, str], dict] = {}
    usable = frame.dropna(subset=["cryptic_mutation"])
    for record in usable.to_dict(orient="records"):
        key = (record["drug"], record["cryptic_gene"], record["cryptic_mutation"])
        lookup.setdefault(key, record)
    return lookup
