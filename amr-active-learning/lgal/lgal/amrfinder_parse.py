"""AMRFinderPlus 4.2.7 TSV parser (PLAN_v6.0 §3). Schema only: no phenotype join."""
from __future__ import annotations
import csv, os
from pathlib import Path
import numpy as np

AMRFINDER_TSV_HEADER = [
    "Name", "Protein id", "Contig id", "Start", "Stop", "Strand",
    "Element symbol", "Element name", "Scope", "Type", "Subtype",
    "Class", "Subclass", "Method", "Target length",
    "Reference sequence length", "% Coverage of reference",
    "% Identity to reference", "Alignment length",
    "Closest reference accession", "Closest reference name",
    "HMM accession", "HMM description",
]
assert len(AMRFINDER_TSV_HEADER) == 23

METHOD_AMR = frozenset({
    "ALLELEX", "EXACTX", "BLASTX", "ALLELEN", "EXACTN", "BLASTN",
    "PARTIAL_CONTIG_ENDX", "PARTIAL_CONTIG_ENDN",
})
METHOD_POINT = frozenset({"POINTX", "POINTN"})
PCE_METHODS = frozenset({"PARTIAL_CONTIG_ENDX", "PARTIAL_CONTIG_ENDN"})

COL = {name: i for i, name in enumerate(AMRFINDER_TSV_HEADER)}

BASE = Path("/workspace/lineageguard/al_redesign")
DB = BASE / "amrfinder_db" / "2026-10-29.1"
TSVDIR = BASE / "pilot_v51" / "amrfinder" / "tsv"
LOGDIR = BASE / "pilot_v51" / "amrfinder" / "log"
FNADIR = BASE / "pilot_v51" / "assemblies" / "fna"


def load_disrupt_genes(taxgroups=("Klebsiella_pneumoniae", "Staphylococcus_aureus")):
    """Gene prefixes in AMRProt-mutation.tsv for the given taxgroups. None may contain '_'."""
    genes = set()
    with open(DB / "AMRProt-mutation.tsv", newline="") as f:
        rd = csv.reader(f, delimiter="\t")
        header = next(rd)
        # columns: taxgroup, ..., standard_mutation_symbol (index 3)
        for row in rd:
            if not row or row[0].startswith("#"):
                continue
            if row[0] in taxgroups:
                genes.add(row[3].split("_", 1)[0])
    for g in genes:
        if "_" in g:
            raise AssertionError(f"POINT_DISRUPT gene name contains underscore: {g}")
    return frozenset(genes)


DISRUPT_GENES = None  # loaded lazily


def disrupt_genes():
    global DISRUPT_GENES
    if DISRUPT_GENES is None:
        DISRUPT_GENES = load_disrupt_genes()
    return DISRUPT_GENES


def disrupt_gene(symbol: str) -> str:
    gene = symbol.split("_", 1)[0]
    if gene not in disrupt_genes():
        raise AssertionError(
            f"POINT_DISRUPT prefix {gene!r} from {symbol!r} is not in AMRProt-mutation.tsv Kp/Sa gene list"
        )
    return gene


def fasta_nonempty(path) -> bool:
    p = Path(path)
    if not p.is_file() or p.stat().st_size == 0:
        return False
    with open(p, "rb") as f:
        return f.read(1) == b">"


def log_exit_ok(path) -> bool:
    """Operational definition of exit status 0: fetch_annotate.sh writes the final TSV
    only on success, and the captured log then contains the AMRFinderPlus completion line.
    The script itself does not write a numeric 'exit 0'."""
    p = Path(path)
    if not p.is_file():
        return False
    text = p.read_text(errors="replace")
    if "exit=0" in text or "exit status 0" in text:
        return True
    return "amrfinder took" in text and "to complete" in text


def read_header_line(path):
    with open(path, newline="") as f:
        line = f.readline()
    if not line:
        return []
    return line.rstrip("\n").split("\t")


def header_ok(path) -> bool:
    return read_header_line(path) == AMRFINDER_TSV_HEADER


def annotation_status(species: str, genome_id: str) -> dict:
    """Validity and reasons. Never joins phenotypes."""
    tsv = TSVDIR / f"{species}_{genome_id}.tsv"
    log = LOGDIR / f"{species}_{genome_id}.log"
    fna = FNADIR / f"{species}_{genome_id}.fna"
    fa = fasta_nonempty(fna)
    lg = log_exit_ok(log)
    exists = tsv.is_file()
    hdr = header_ok(tsv) if exists else False
    n_data = 0
    if exists and hdr:
        with open(tsv, newline="") as f:
            next(f, None)
            n_data = sum(1 for line in f if line.strip())
    valid = bool(fa and lg and exists and hdr)
    return dict(species=species, genome_id=genome_id, fasta_ok=fa, log_ok=lg,
                tsv_exists=exists, header_ok=hdr, n_data=n_data, valid=valid,
                path=str(tsv) if exists else "")


def keep_row(typ, scope, subtype, method) -> bool:
    if typ != "AMR" or scope != "core":
        return False
    if subtype == "AMR":
        return method in METHOD_AMR
    if subtype in ("POINT", "POINT_DISRUPT"):
        return method in METHOD_POINT
    return False


def parse_kept_rows(path):
    """Yield dicts for rows passing §3.2. No phenotype fields."""
    with open(path, newline="") as f:
        first = f.readline()
        if first.rstrip("\n").split("\t") != AMRFINDER_TSV_HEADER:
            raise ValueError(f"bad header: {path}")
        for line in f:
            if not line.strip():
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) != 23:
                raise ValueError(f"row has {len(cols)} fields in {path}")
            typ, scope, subtype, method = cols[COL["Type"]], cols[COL["Scope"]], cols[COL["Subtype"]], cols[COL["Method"]]
            if not keep_row(typ, scope, subtype, method):
                continue
            cov = cols[COL["% Coverage of reference"]]
            try:
                cov_f = float(cov) if cov not in ("", "-") else None
            except ValueError:
                cov_f = None
            yield dict(symbol=cols[COL["Element symbol"]], subtype=subtype, method=method,
                       subclass=cols[COL["Subclass"]], coverage=cov_f)


def feature_units_from_rows(rows):
    """Set of §3.3 feature unit names from kept rows."""
    units = set()
    for r in rows:
        if r["subtype"] == "POINT_DISRUPT":
            units.add(disrupt_gene(r["symbol"]) + "_DISRUPT")
        else:
            units.add(r["symbol"])
    return units


def tokens(subclass: str):
    return [t.strip() for t in subclass.split("/") if t.strip()]
