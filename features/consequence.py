"""Deterministic consequence classes from CRyPTIC mutation strings.

The strings are the gnomonicus calls shipped in MUTATIONS.parquet. This is
not a second annotator. Ambiguous tokens (x/z and non-standard letters) are
not called as present.
"""

from __future__ import annotations

import re

_AA = "ACDEFGHIKLMNPQRSTVWY"
_PROTEIN = re.compile(rf"^([{_AA}])(\d+)([{_AA}])$")
_STOP = re.compile(rf"^([{_AA}])(\d+)\*$")
# gnomonicus writes the reference base, then the signed position, then the alt
# base: c-15t, a-10c, g-17t. A pattern that requires a literal leading "c"
# drops every promoter whose reference base is not C.
_PROMOTER = re.compile(r"^([acgt])(-?\d+)([acgt])$")
_INDEL = re.compile(r"^(-?\d+)_(ins|del)_([acgt]+)$")


def is_confident_call(mutation: str) -> bool:
    text = str(mutation)
    return bool(_PROTEIN.match(text) or _STOP.match(text) or _PROMOTER.match(text) or _INDEL.match(text))


def parse_protein(mutation: str) -> tuple[str, int, str] | None:
    match = _PROTEIN.match(str(mutation)) or _STOP.match(str(mutation))
    if not match:
        return None
    return match.group(1), int(match.group(2)), match.group(3)


def coding_codon(mutation: str, amino_acid_number: float | None = None) -> int | None:
    """Codon index for a truncating call.

    The amino-acid column wins when it is present. A coding indel such as
    ``1343_del_a`` has no amino-acid column in CRyPTIC; its c. coordinate is
    the codon ``(position - 1) // 3 + 1``. An upstream coordinate stays missing.
    """
    if amino_acid_number is not None and amino_acid_number == amino_acid_number:
        return int(amino_acid_number)
    parsed = parse_protein(mutation)
    if parsed is not None:
        return parsed[1]
    indel = _INDEL.match(str(mutation))
    if indel is None:
        return None
    position = int(indel.group(1))
    if position <= 0:
        return None
    return (position - 1) // 3 + 1


def consequence(mutation: str, *, indel_length: float | None = None) -> str:
    text = str(mutation)
    protein = _PROTEIN.match(text)
    if protein:
        if protein.group(1) == "M" and protein.group(2) == "1" and protein.group(3) != "M":
            return "start_loss"
        if protein.group(1) == protein.group(3):
            return "synonymous"
        return "missense"
    if _STOP.match(text):
        return "nonsense"
    if _PROMOTER.match(text):
        return "promoter"
    indel = _INDEL.match(text)
    if indel:
        length = len(indel.group(3))
        if length % 3 != 0:
            return "frameshift"
        return "inframe_indel"
    if indel_length is not None and indel_length == indel_length and int(indel_length) % 3 != 0:
        return "frameshift"
    return "other"


def is_nonsilent(kind: str) -> bool:
    return kind in {"missense", "nonsense", "frameshift", "inframe_indel", "start_loss"}
