"""WHO variant strings as CRyPTIC mutation tokens.

The string join in ``canonical_cryptic_key`` keeps the gene written in the WHO
variant. CRyPTIC names an inhA upstream base on fabG1 when that base sits
nearer fabG1, and it writes the reference base that is actually there.
An amino-acid stop is not stored as ``C131*`` or as ``C131X``. Rows whose
alternate codon contains ``x`` are ambiguous and ``IS_NULL`` is set. A stop
is therefore matched to a coding indel at that codon, not to the X token.
"""

from __future__ import annotations

import re

from features.alleles import Locus, c_to_genome, reference_codon
from features.catalogue import canonical_cryptic_key

_NUC = re.compile(
    r"^(?P<gene>[A-Za-z0-9]+)_c\.(?P<pos>-?\d+)(?P<ref>[ACGT])>(?P<alt>[ACGT])$"
)
_PROT = re.compile(
    r"^(?P<gene>[A-Za-z0-9]+)_p\.(?P<ref>[A-Z][a-z]{2})(?P<pos>\d+)(?P<alt>[A-Z][a-z]{2}|\*)$"
)
_LOF = re.compile(r"^(?P<gene>[A-Za-z0-9]+)_(?P<kind>LoF|deletion)$")
_START = re.compile(r"^(?P<gene>[A-Za-z0-9]+)_p\.(?:Met1\?|0\?)$")

# Bacterial code 11. TGA is a stop in H37Rv. The table in features.alleles
# maps TGA to W and is not used here.
_CODE11 = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L", "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*", "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L", "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q", "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M", "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K", "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V", "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E", "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}

# A base this far upstream of a CDS can still be that gene's promoter.
_UPSTREAM = 80


def genome_to_c(locus: Locus, pos: int) -> int:
    """Inverse of ``c_to_genome`` for one genomic coordinate."""
    if locus.strand == "+":
        if pos >= locus.start:
            return pos - locus.start + 1
        return pos - locus.start
    if pos <= locus.five_prime:
        return locus.five_prime - pos + 1
    return locus.five_prime - pos


def _nearest_locus(loci: dict[str, Locus], pos: int) -> tuple[str, Locus, int] | None:
    best: tuple[int, str, Locus, int] | None = None
    for name, locus in loci.items():
        coding = genome_to_c(locus, pos)
        length = locus.end - locus.start + 1
        if coding < -_UPSTREAM or coding > length + 3:
            continue
        score = abs(coding)
        if best is None or score < best[0]:
            best = (score, name, locus, coding)
    if best is None:
        return None
    return best[1], best[2], best[3]


def _coding_token(genome: str, locus: Locus, c_pos: int, ref: str, alt: str) -> tuple[str, str] | None:
    if c_pos <= 0 or not genome:
        return None
    amino = (c_pos - 1) // 3 + 1
    offset = (c_pos - 1) % 3
    codon = reference_codon(genome, locus, amino)
    if len(codon) != 3 or codon[offset] != ref.upper():
        return None
    mutated = list(codon)
    mutated[offset] = alt.upper()
    ref_aa = _CODE11.get(codon)
    alt_aa = _CODE11.get("".join(mutated))
    if ref_aa is None or alt_aa is None or alt_aa == "*":
        # A nucleotide stop is not a CRyPTIC amino-acid token. The indel
        # codon match covers frameshifts. An ambiguous X token is not a stop.
        return None
    return locus.gene, f"{ref_aa}{amino}{alt_aa}"


def call_matches_classified(
    gene: str,
    mutation: str,
    kind: str,
    codon: int | None,
    classified: dict,
) -> bool:
    """True when one CRyPTIC row satisfies one classified WHO variant.

    An amino-acid stop matches a coding indel at that codon. A loss-of-function
    row matches nonsense, frameshift, or start loss in that gene. An ambiguous
    ``X`` token is not a stop and does not match.
    """
    token = classified.get("token")
    if token is not None and (str(gene), str(mutation)) == token:
        return True
    ter = classified.get("ter_codon")
    if ter is not None and codon is not None and (str(gene), int(codon)) == ter:
        if kind in {"frameshift", "inframe_indel"}:
            return True
    lof = classified.get("lof")
    if lof is not None and str(gene) == lof and kind in {"nonsense", "frameshift", "start_loss"}:
        return True
    start = classified.get("start")
    if start is not None and str(gene) == start and kind == "start_loss":
        return True
    return False


def classify_who_variant(
    variant: str,
    loci: dict[str, Locus],
    genome: str | None = None,
) -> dict:
    """One WHO variant as tokens the CRyPTIC table can contain.

    ``token`` is an exact (gene, mutation) pair. ``ter_codon`` is a stop whose
    CRyPTIC row is an indel at that codon. ``lof`` and ``start`` are aggregate
    catalogue rows.
    """
    text = str(variant)
    out = {"variant": text, "token": None, "ter_codon": None, "lof": None, "start": None}
    start = _START.match(text)
    if start:
        out["start"] = start.group("gene")
        return out
    lof = _LOF.match(text)
    if lof:
        out["lof"] = lof.group("gene")
        return out
    nucleotide = _NUC.match(text)
    if nucleotide and nucleotide.group("gene") in loci:
        named = loci[nucleotide.group("gene")]
        genomic = c_to_genome(named, int(nucleotide.group("pos")))
        nearest = _nearest_locus(loci, genomic)
        if nearest is None:
            out["token"] = canonical_cryptic_key(text)
            return out
        gene, locus, coding = nearest
        ref = nucleotide.group("ref").lower()
        alt = nucleotide.group("alt").lower()
        if coding <= 0:
            out["token"] = (gene, f"{ref}{coding}{alt}")
            return out
        if genome:
            out["token"] = _coding_token(genome, locus, coding, ref, alt)
        return out
    protein = _PROT.match(text)
    if protein and protein.group("alt") in {"*", "Ter"}:
        out["ter_codon"] = (protein.group("gene"), int(protein.group("pos")))
        return out
    out["token"] = canonical_cryptic_key(text)
    return out
