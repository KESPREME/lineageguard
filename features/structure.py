"""Label-free rpoB distances to rifampicin in PDB 5UHC.

H37Rv codon numbers come from translating NC_000962.3 with the rpoB CDS
coordinates. Those codons are aligned to the structure sequence. The offset
is whatever makes the translated CDS a unique substring of the structure
sequence. It is not hard-coded.
"""

from __future__ import annotations

import math
from pathlib import Path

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
AA3_TO_1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
}


def read_fasta(path: Path) -> str:
    parts: list[str] = []
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            continue
        parts.append(line.strip())
    return "".join(parts).upper()


def translate_cds(genome: str, start: int, end: int, strand: str) -> str:
    """1-based inclusive CDS. ``start`` and ``end`` may be given low-to-high."""
    low, high = (start, end) if start <= end else (end, start)
    cds = genome[low - 1 : high]
    if strand == "-":
        cds = cds.translate(str.maketrans("ACGT", "TGCA"))[::-1]
    protein = []
    for index in range(0, len(cds) - 2, 3):
        protein.append(CODON.get(cds[index : index + 3], "X"))
    if protein and protein[-1] == "*":
        protein.pop()
    return "".join(protein)


def _structure_sequence(cif_text: str, entity_id: str) -> dict[int, str]:
    sequence: dict[int, str] = {}
    in_scheme = False
    seen_header = False
    for line in cif_text.splitlines():
        if line.startswith("_pdbx_poly_seq_scheme.asym_id"):
            in_scheme = True
            continue
        if not in_scheme:
            continue
        if line.startswith("_pdbx_poly_seq_scheme."):
            continue
        if line.startswith("#") or line.startswith("loop_"):
            if seen_header:
                break
            continue
        parts = line.split()
        if len(parts) < 4:
            continue
        seen_header = True
        # asym entity seq_id mon_id ...
        if parts[1] != entity_id:
            continue
        sequence[int(parts[2])] = AA3_TO_1.get(parts[3].upper(), "X")
    if not sequence:
        raise ValueError(f"No pdbx_poly_seq_scheme rows for entity {entity_id}.")
    return sequence


def _ligand_atoms(cif_text: str, ligand: str) -> list[tuple[float, float, float]]:
    atoms: list[tuple[float, float, float]] = []
    in_atom = False
    seen = False
    for line in cif_text.splitlines():
        if line.startswith("_atom_site.group_PDB"):
            in_atom = True
            continue
        if not in_atom:
            continue
        if line.startswith("_atom_site."):
            continue
        if line.startswith("#") or line.startswith("loop_"):
            if seen:
                break
            continue
        if not (line.startswith("ATOM") or line.startswith("HETATM")):
            continue
        seen = True
        parts = line.split()
        if len(parts) < 13 or parts[5] != ligand:
            continue
        if parts[3].startswith("H"):
            continue
        atoms.append((float(parts[10]), float(parts[11]), float(parts[12])))
    if not atoms:
        raise ValueError(f"No heavy atoms found for ligand {ligand}.")
    return atoms


def _residue_atoms(cif_text: str, entity_id: str) -> dict[int, list[tuple[float, float, float]]]:
    residues: dict[int, list[tuple[float, float, float]]] = {}
    in_atom = False
    seen = False
    for line in cif_text.splitlines():
        if line.startswith("_atom_site.group_PDB"):
            in_atom = True
            continue
        if not in_atom:
            continue
        if line.startswith("_atom_site."):
            continue
        if line.startswith("#") or line.startswith("loop_"):
            if seen:
                break
            continue
        if not line.startswith("ATOM"):
            continue
        seen = True
        parts = line.split()
        if len(parts) < 13 or parts[7] != entity_id:
            continue
        if parts[3].startswith("H"):
            continue
        residues.setdefault(int(parts[8]), []).append(
            (float(parts[10]), float(parts[11]), float(parts[12]))
        )
    return residues


def align_offset(cds_protein: str, structure: dict[int, str]) -> int:
    start_seq = min(structure)
    end_seq = max(structure)
    ordered = "".join(structure.get(index, "-") for index in range(start_seq, end_seq + 1))
    index = ordered.find(cds_protein)
    if index < 0:
        raise ValueError("Translated rpoB CDS is not a substring of the 5UHC beta sequence.")
    if ordered.find(cds_protein, index + 1) != -1:
        raise ValueError("Translated rpoB CDS matches the structure sequence more than once.")
    # structure seq_id of H37Rv codon 1
    return start_seq + index


def min_distance(residue_atoms: list[tuple[float, float, float]], ligand: list[tuple[float, float, float]]) -> float:
    best = math.inf
    for left in residue_atoms:
        for right in ligand:
            dist = (left[0] - right[0]) ** 2 + (left[1] - right[1]) ** 2 + (left[2] - right[2]) ** 2
            if dist < best:
                best = dist
    return math.sqrt(best)


def rpoB_ligand_distances(  # noqa: N802 — name follows the gene symbol used in the protocol.
    fasta: Path,
    cif: Path,
    *,
    cds_start: int = 759807,
    cds_end: int = 763325,
    ligand: str = "RFP",
    entity_id: str = "2",
) -> dict[int, float]:
    genome = read_fasta(fasta)
    protein = translate_cds(genome, cds_start, cds_end, "+")
    text = cif.read_text(errors="replace")
    structure = _structure_sequence(text, entity_id)
    offset = align_offset(protein, structure)
    ligand_atoms = _ligand_atoms(text, ligand)
    residues = _residue_atoms(text, entity_id)
    distances: dict[int, float] = {}
    for codon in range(1, len(protein) + 1):
        seq_id = offset + codon - 1
        atoms = residues.get(seq_id)
        if not atoms:
            continue
        distances[codon] = min_distance(atoms, ligand_atoms)
    distances_meta = distances
    distances_meta_offset = offset  # inspected by callers via the function return only
    # Stash the offset on the function for the stage-1 report without a second return type.
    rpoB_ligand_distances.last_offset = offset  # type: ignore[attr-defined]
    rpoB_ligand_distances.last_protein_length = len(protein)  # type: ignore[attr-defined]
    return distances_meta
