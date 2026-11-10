"""Genome positions for VARIANTS rows.

``NUCLEOTIDE_INDEX`` is checked against a position derived from the feature
table, the strand, and ``GENE_POSITION`` / ``CODON_IDX``. The reference base
is then checked against NC_000962.3. Nothing here reads a phenotype.
"""

from __future__ import annotations

from pathlib import Path

from features.alleles import Locus


def loci_from_feature_table(path: Path) -> dict[str, Locus]:
    """Gene coordinates from AL123456.3.ft. Coordinates are 1-based and inclusive."""
    loci: dict[str, Locus] = {}
    pending: tuple[int, int, str] | None = None
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        parts = line.split()
        if len(parts) >= 3 and parts[2] == "gene" and parts[0].lstrip("-").isdigit():
            start = int(parts[0])
            end = int(parts[1])
            pending = (start, end, "+" if start <= end else "-")
            continue
        if pending is not None and len(parts) >= 2 and parts[0] == "gene":
            low, high = sorted((pending[0], pending[1]))
            loci[parts[1]] = Locus(parts[1], low, high, pending[2])
            pending = None
            continue
        if parts and parts[0].lstrip("-").isdigit():
            pending = None
    return loci


def derived_genome_position(locus: Locus, gene_position: float | None, codon_index: float | None) -> int | None:
    """1-based genomic position.

    A codon row uses the amino-acid number in ``GENE_POSITION`` and the
    0-based base inside the codon in ``CODON_IDX``. A row with no codon index
    uses ``GENE_POSITION`` as a signed offset from the coding start: negative
    values are upstream.
    """
    if gene_position is None:
        return None
    if codon_index is not None and gene_position > 0:
        amino = int(gene_position)
        offset = int(codon_index)
        if locus.strand == "+":
            return locus.start + (amino - 1) * 3 + offset
        return locus.five_prime - (amino - 1) * 3 - offset
    offset = int(gene_position)
    if locus.strand == "+":
        return locus.start + offset if offset < 0 else locus.start + offset - 1
    if offset < 0:
        return locus.five_prime - offset
    return locus.five_prime - offset + 1
