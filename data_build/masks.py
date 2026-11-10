"""Interval masks for SNP distances. None of these is the primary mask.

The primary mask is unset (open decision U5). Distances are computed under
each mask that is supplied and the choice is not locked.
"""

from __future__ import annotations

from pathlib import Path

# Web Annex B counts 812 bp upstream of the inhA CDS and treats fabG1
# nucleotide changes in that window as inhA upstream. That window is masked
# with the drug-resistance CDS intervals. No other upstream width is assumed.
INHA_UPSTREAM = 812


def parse_bed(path: Path) -> list[tuple[int, int]]:
    """BED is 0-based, half-open. Returns that same coordinate system."""
    intervals = []
    for line in path.read_text(encoding="utf-8").splitlines():
        if not line or line.startswith("#") or line.startswith("track") or line.startswith("browser"):
            continue
        parts = line.split()
        if len(parts) < 3:
            continue
        intervals.append((int(parts[1]), int(parts[2])))
    return _merge(intervals)


def drug_resistance_intervals(loci: dict) -> list[tuple[int, int]]:
    """CDS intervals from the study config, plus the documented inhA upstream window.

    Config coordinates are 1-based and inclusive. The returned intervals are
    0-based and half-open, matching BED.
    """
    raw = []
    for locus in loci.values():
        raw.append((locus.start - 1, locus.end))
        if locus.gene == "inhA" and locus.strand == "+":
            raw.append((locus.start - 1 - INHA_UPSTREAM, locus.start - 1))
    return _merge(raw)


def pe_ppe_and_repeats(feature_table: Path) -> list[tuple[int, int]]:
    """PE/PPE genes and repeat or mobile intervals from an INSDC feature table.

    Coordinates in that table are 1-based and inclusive.
    """
    intervals = []
    current = None
    gene = ""
    product = ""
    for line in feature_table.read_text(encoding="utf-8", errors="replace").splitlines():
        if not line or line.startswith(">"):
            continue
        if line[0].isdigit():
            if current is not None and _keep(current[2], gene, product):
                intervals.append((current[0] - 1, current[1]))
            parts = line.split("\t")
            if len(parts) < 3:
                current = None
                continue
            current = (int(parts[0]), int(parts[1]), parts[2].strip())
            gene = ""
            product = ""
            continue
        text = line.strip()
        if text.startswith("gene\t"):
            gene = text.split("\t", 1)[1].strip()
        elif text.startswith("product\t"):
            product = text.split("\t", 1)[1].strip()
    if current is not None and _keep(current[2], gene, product):
        intervals.append((current[0] - 1, current[1]))
    return _merge(intervals)


def _keep(kind: str, gene: str, product: str) -> bool:
    name = gene.upper()
    if name.startswith("PE") or name.startswith("PPE"):
        return True
    low = product.lower()
    if "transposase" in low or "insertion sequence" in low or "repeat" in low:
        return True
    if kind in {"repeat_region", "mobile_element"}:
        return True
    if name.startswith("IS") and len(name) > 2 and name[2].isdigit():
        return True
    return False


def union_intervals(*groups: list[tuple[int, int]]) -> list[tuple[int, int]]:
    pooled = []
    for group in groups:
        pooled.extend(group)
    return _merge(pooled)


def write_bed(path: Path, intervals: list[tuple[int, int]], *, header: str) -> None:
    lines = [f"# {header}"]
    for start, end in intervals:
        lines.append(f"NC_000962.3\t{start}\t{end}")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def _merge(intervals: list[tuple[int, int]]) -> list[tuple[int, int]]:
    if not intervals:
        return []
    ordered = sorted(intervals)
    merged = [list(ordered[0])]
    for start, end in ordered[1:]:
        if start <= merged[-1][1]:
            merged[-1][1] = max(merged[-1][1], end)
        else:
            merged.append([start, end])
    return [(start, end) for start, end in merged]
