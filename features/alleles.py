"""Genome positions for WHO c. strings and CRyPTIC mutation tokens.

WHO names some fabG1 changes as inhA upstream coordinates, and some furA–katG
changes as katG upstream coordinates. Joining on the gene name in the string
misses those rows. The join key is the genomic position plus the genomic
reference and alternate bases.

CRyPTIC REF/ALT strings for a minus-strand gene are in the coding orientation.
They are reverse-complemented before the join.
"""

from __future__ import annotations

import re
from dataclasses import dataclass

from features.consequence import _INDEL, _PROMOTER, parse_protein

_COMP = str.maketrans("ACGT", "TGCA")
_SNV = re.compile(
    r"^(?P<gene>[A-Za-z0-9]+)_c\.(?P<pos>-?\d+)(?P<ref>[ACGT])>(?P<alt>[ACGT])$"
)
_DEL = re.compile(
    r"^(?P<gene>[A-Za-z0-9]+)_c\.(?P<start>-?\d+)(?:_(?P<end>-?\d+))?del(?P<seq>[ACGT]*)$"
)
_DUP = re.compile(
    r"^(?P<gene>[A-Za-z0-9]+)_c\.(?P<start>-?\d+)(?:_(?P<end>-?\d+))?dup(?P<seq>[ACGT]*)$"
)
_INS = re.compile(
    r"^(?P<gene>[A-Za-z0-9]+)_c\.(?P<start>-?\d+)_(?P<end>-?\d+)ins(?P<seq>[ACGT]+)$"
)
_FEATURE = re.compile(
    r"^(?P<gene>[A-Za-z0-9]+)_(?P<kind>LoF|deletion)$|^(?P<bare>RRDR)$"
)
_START = re.compile(r"^(?P<gene>[A-Za-z0-9]+)_p\.(Met1\?|0\?)$")

CODON = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "TGT": "C", "TGC": "C", "TGA": "W", "TGG": "W",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}
AA1_TO_CODONS: dict[str, list[str]] = {}
for _codon, _aa in CODON.items():
    AA1_TO_CODONS.setdefault(_aa, []).append(_codon)

AA3 = {
    "Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C",
    "Gln": "Q", "Glu": "E", "Gly": "G", "His": "H", "Ile": "I",
    "Leu": "L", "Lys": "K", "Met": "M", "Phe": "F", "Pro": "P",
    "Ser": "S", "Thr": "T", "Trp": "W", "Tyr": "Y", "Val": "V",
    "Ter": "*",
}


@dataclass(frozen=True)
class Locus:
    gene: str
    start: int
    end: int
    strand: str

    @property
    def five_prime(self) -> int:
        return self.start if self.strand == "+" else self.end


@dataclass(frozen=True)
class Allele:
    """One genomic edit. Positions are 1-based. Bases are genomic, uppercase."""

    pos: int
    ref: str
    alt: str

    def key(self) -> tuple[int, str, str]:
        return (self.pos, self.ref, self.alt)


def complement(base: str) -> str:
    return base.upper().translate(_COMP)


def c_to_genome(locus: Locus, c_pos: int) -> int:
    """HGVS c. position to a 1-based genomic coordinate.

    c.1 is the first base of the CDS. c.-1 is the first base upstream of it.
    """
    if locus.strand == "+":
        if c_pos > 0:
            return locus.start + c_pos - 1
        return locus.start + c_pos
    if c_pos > 0:
        return locus.five_prime - (c_pos - 1)
    return locus.five_prime - c_pos


def coding_base_to_genomic(locus: Locus, c_pos: int, coding_base: str) -> tuple[int, str]:
    pos = c_to_genome(locus, c_pos)
    base = coding_base.upper()
    if locus.strand == "-":
        base = complement(base)
    return pos, base


def parse_positions(value: object) -> list[int]:
    text = "" if value is None else str(value).strip()
    if not text or text.lower() == "nan":
        return []
    parts = re.split(r"[;,\s]+", text)
    out = []
    for part in parts:
        if not part or part.upper() in {"NA", "NAN", "NONE"}:
            continue
        out.append(int(float(part)))
    return out


def left_normalize(pos: int, ref: str, alt: str, genome: str) -> tuple[int, str, str]:
    """1-based VCF-style left alignment against ``genome`` (uppercase)."""
    ref = ref.upper()
    alt = alt.upper()
    while len(ref) > 1 and len(alt) > 1 and ref[-1] == alt[-1]:
        ref = ref[:-1]
        alt = alt[:-1]
    while len(ref) > 1 and len(alt) > 1 and ref[0] == alt[0]:
        ref = ref[1:]
        alt = alt[1:]
        pos += 1
    while pos > 1 and (len(ref) != len(alt)):
        prev = genome[pos - 2]
        longer = ref if len(ref) >= len(alt) else alt
        if not longer or prev != longer[-1]:
            break
        ref = prev + ref[:-1]
        alt = prev + alt[:-1]
        pos -= 1
    return pos, ref, alt


def reference_codon(genome: str, locus: Locus, amino_acid: int) -> str:
    """Coding-orientation codon, or empty if it runs off the contig."""
    if amino_acid < 1:
        return ""
    if locus.strand == "+":
        start0 = locus.start + (amino_acid - 1) * 3 - 1
        codon = genome[start0 : start0 + 3]
        return codon if len(codon) == 3 else ""
    # 5' base of this codon, then two more bases downstream (lower coordinates).
    five = locus.five_prime - (amino_acid - 1) * 3
    bases = []
    for offset in range(3):
        index = five - offset - 1
        if index < 0 or index >= len(genome):
            return ""
        bases.append(genome[index])
    return complement("".join(bases))


def _snv_allele(locus: Locus, c_pos: int, coding_ref: str, coding_alt: str) -> Allele:
    pos, ref = coding_base_to_genomic(locus, c_pos, coding_ref)
    genomic_alt = coding_alt.upper() if locus.strand == "+" else complement(coding_alt)
    return Allele(pos, ref, genomic_alt)


def cryptic_alleles(
    genome: str,
    loci: dict[str, Locus],
    *,
    gene: str,
    mutation: str,
    ref: str | None,
    alt: str | None,
) -> list[Allele]:
    """Genomic alleles for one CRyPTIC token. Empty if the token is not a simple call."""
    locus = loci.get(gene)
    if locus is None:
        return []
    text = str(mutation)
    promoter = _PROMOTER.match(text)
    if promoter:
        coding_ref, c_pos, coding_alt = promoter.group(1), int(promoter.group(2)), promoter.group(3)
        return [_snv_allele(locus, c_pos, coding_ref, coding_alt)]
    protein = parse_protein(text)
    if protein and ref and alt and len(str(ref)) == len(str(alt)) and len(str(ref)) >= 1:
        amino = protein[1]
        codon_ref = str(ref).lower()
        codon_alt = str(alt).lower()
        alleles = []
        if locus.strand == "+":
            codon_start_c = (amino - 1) * 3 + 1
        else:
            codon_start_c = (amino - 1) * 3 + 1
        for index, (left, right) in enumerate(zip(codon_ref, codon_alt)):
            if left == right:
                continue
            alleles.append(_snv_allele(locus, codon_start_c + index, left, right))
        return alleles
    indel = _INDEL.match(text)
    if indel:
        c_pos = int(indel.group(1))
        kind = indel.group(2)
        seq = indel.group(3).upper()
        return _indel_alleles(genome, locus, c_pos, kind, seq)
    return []


def _indel_alleles(genome: str, locus: Locus, c_pos: int, kind: str, seq: str) -> list[Allele]:
    """One normalised indel allele. ``seq`` is in coding orientation."""
    if kind == "del":
        positions = []
        genomic_bases = []
        step = 1 if c_pos > 0 else -1
        # A deletion written at a positive c. position removes the following bases.
        cursor = c_pos
        for coding_base in seq:
            pos, genomic_base = coding_base_to_genomic(locus, cursor, coding_base)
            positions.append(pos)
            genomic_bases.append(genomic_base)
            cursor += 1 if c_pos > 0 else -1
        if not positions:
            return []
        # Anchor on the genomic base before the lowest deleted position.
        low = min(positions)
        if low <= 1:
            return []
        anchor = genome[low - 2]
        ref = anchor + "".join(
            genome[pos - 1] for pos in range(low, low + len(seq))
        )
        alt = anchor
        norm_pos, norm_ref, norm_alt = left_normalize(low - 1, ref, alt, genome)
        return [Allele(norm_pos, norm_ref, norm_alt)]
    # Insertion before the base at c_pos (HGVS ins sits between the two coordinates).
    anchor_pos = c_to_genome(locus, c_pos if c_pos > 0 else c_pos)
    genomic_inserted = seq if locus.strand == "+" else complement(seq)[::-1]
    if anchor_pos < 1 or anchor_pos > len(genome):
        return []
    anchor = genome[anchor_pos - 1]
    ref = anchor
    alt = anchor + genomic_inserted
    norm_pos, norm_ref, norm_alt = left_normalize(anchor_pos, ref, alt, genome)
    return [Allele(norm_pos, norm_ref, norm_alt)]


def who_snv_allele(loci: dict[str, Locus], variant: str, genomic_position: object) -> Allele | None:
    match = _SNV.match(str(variant))
    if not match:
        return None
    locus = loci.get(match.group("gene"))
    if isinstance(genomic_position, (list, tuple)):
        positions = [int(item) for item in genomic_position]
    else:
        positions = parse_positions(genomic_position)
    if locus is None or len(positions) != 1:
        return None
    coding_ref = match.group("ref")
    coding_alt = match.group("alt")
    genomic_ref = coding_ref if locus.strand == "+" else complement(coding_ref)
    genomic_alt = coding_alt if locus.strand == "+" else complement(coding_alt)
    return Allele(positions[0], genomic_ref, genomic_alt)


def inha_upstream_window(inha: Locus, width: int = 812) -> tuple[int, int]:
    """Inclusive genomic window upstream of inhA, on the plus strand.

    Web Annex B counts 812 bp upstream of the inhA CDS and says fabG1 is
    analysed on the nucleotide level inside that window.
    """
    if inha.strand != "+":
        raise ValueError("This window is defined for the plus-strand inhA CDS.")
    return inha.start - width, inha.start - 1
