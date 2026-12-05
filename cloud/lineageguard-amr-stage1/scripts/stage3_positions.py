"""Derive VARIANTS genome positions and cross-check them against the FASTA archive.

No phenotype column is read. No decoded FASTA is written.
"""

from __future__ import annotations

import hashlib
import json
import random
import re
import sys
import urllib.request
from pathlib import Path

import pandas as pd
import pyarrow.parquet as pq

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from core.hashing import sha256_file  # noqa: E402
from core.timeutil import now_stamps  # noqa: E402
from data_build.variant_positions import derived_genome_position, loci_from_feature_table  # noqa: E402
from features.who_map import load_genome  # noqa: E402

ARCHIVE = Path("/tmp/FASTA_FILES.encoded")
VARIANTS = ROOT / "data" / "raw" / "cryptic" / "VARIANTS.parquet"
WGS = ROOT / "data" / "raw" / "cryptic" / "WGS_SAMPLES.parquet"
FT = ROOT / "data" / "raw" / "reference" / "AL123456.3.ft"
FASTA = ROOT / "data" / "raw" / "cryptic" / "NC_000962.3.fasta"
SNV = re.compile(r"^(?P<pos>\d+)(?P<ref>[acgt])>(?P<alt>[acgt])$")
MARIN_URLS = (
    "https://raw.githubusercontent.com/farhat-lab/genomics_scripts/master/masks/marin-rlc.bed",
    "https://gitlab.com/farhat-lab/genomics_scripts/-/raw/master/masks/marin-rlc.bed",
    "https://www.biorxiv.org/content/biorxiv/early/2021/10/29/2021.10.27.466159/DC13/embed/media-13.gz",
)


def _getv(buf: bytes, offset: int) -> tuple[int, int]:
    value = shift = 0
    for _ in range(10):
        byte = buf[offset]
        offset += 1
        value |= (byte & 127) << shift
        if not byte & 128:
            return value, offset
        shift += 7
    raise ValueError("bad varint")


def _get8(buf: bytes, offset: int) -> tuple[int, int]:
    return int.from_bytes(buf[offset : offset + 8], "little"), offset + 8


def _table_check(genome: str, loci: dict) -> dict:
    """Every non-null SNV in rpoB, fabG1 and katG."""
    frame = pq.read_table(
        VARIANTS,
        columns=["GENE", "GENE_POSITION", "CODON_IDX", "NUCLEOTIDE_INDEX", "VARIANT", "IS_NULL"],
        filters=[("GENE", "in", ["rpoB", "fabG1", "katG"]), ("IS_NULL", "=", False)],
    ).to_pandas()
    if "VARIANT" not in frame.columns:
        frame = frame.reset_index()
    checked = 0
    mismatches = []
    skipped = 0
    for record in frame.itertuples(index=False):
        match = SNV.match(str(record.VARIANT))
        if match is None:
            skipped += 1
            continue
        locus = loci.get(str(record.GENE))
        if locus is None:
            skipped += 1
            continue
        gene_position = None if pd.isna(record.GENE_POSITION) else float(record.GENE_POSITION)
        codon_index = None if pd.isna(record.CODON_IDX) else float(record.CODON_IDX)
        derived = derived_genome_position(locus, gene_position, codon_index)
        indexed = None if pd.isna(record.NUCLEOTIDE_INDEX) else int(record.NUCLEOTIDE_INDEX)
        stated = int(match.group("pos"))
        ref = match.group("ref").upper()
        genome_base = genome[stated - 1] if 0 < stated <= len(genome) else ""
        ok = derived == indexed == stated and genome_base == ref
        checked += 1
        if not ok and len(mismatches) < 20:
            mismatches.append(
                {
                    "gene": str(record.GENE),
                    "variant": str(record.VARIANT),
                    "derived": derived,
                    "nucleotide_index": indexed,
                    "stated": stated,
                    "genome_base": genome_base,
                    "variant_ref": ref,
                }
            )
    return {"rows_checked": checked, "rows_skipped_not_snv": skipped, "mismatches": mismatches}


def _sample_queries(rng: random.Random, loci: dict, accession_of: dict[str, str]) -> list[dict]:
    wanted: list[dict] = []
    pf = pq.ParquetFile(VARIANTS)
    seen = 0
    for batch in pf.iter_batches(
        batch_size=200_000,
        columns=["UNIQUEID", "GENE", "GENE_POSITION", "CODON_IDX", "NUCLEOTIDE_INDEX", "VARIANT", "IS_NULL", "IS_MINOR"],
    ):
        frame = batch.to_pandas()
        if "VARIANT" not in frame.columns:
            frame = frame.reset_index()
        for record in frame.itertuples(index=False):
            if bool(record.IS_NULL) or bool(record.IS_MINOR):
                continue
            match = SNV.match(str(record.VARIANT))
            if match is None or str(record.GENE) not in loci:
                continue
            accession = accession_of.get(str(record.UNIQUEID))
            if accession is None:
                continue
            seen += 1
            item = {
                "uniqueid": str(record.UNIQUEID),
                "accession": accession,
                "gene": str(record.GENE),
                "variant": str(record.VARIANT),
                "pos": int(match.group("pos")),
                "ref": match.group("ref").upper(),
                "alt": match.group("alt").upper(),
                "gene_position": None if pd.isna(record.GENE_POSITION) else float(record.GENE_POSITION),
                "codon_index": None if pd.isna(record.CODON_IDX) else float(record.CODON_IDX),
            }
            if len(wanted) < 1500:
                wanted.append(item)
            else:
                slot = rng.randrange(seen)
                if slot < 1500:
                    wanted[slot] = item
    return wanted


def _archive_bases(queries: list[dict]) -> tuple[dict, set[str]]:
    by_accession: dict[str, set[int]] = {}
    for item in queries:
        by_accession.setdefault(item["accession"], set()).add(item["pos"])
    data = ARCHIVE.read_bytes()
    offset = 0
    magic = data[offset : offset + 8]
    offset += 8
    version, offset = _get8(data, offset)
    _length, offset = _get8(data, offset)
    offset += 32
    _flags, offset = _get8(data, offset)
    count, offset = _get8(data, offset)
    if magic != b"CRYPTIC\x01" or version != 2:
        raise RuntimeError("archive header is not cryptic version 2")
    found: dict[str, dict[int, str]] = {name: {} for name in by_accession}
    seen: set[str] = set()
    for _index in range(count):
        name_len, offset = _getv(data, offset)
        name = data[offset : offset + name_len].decode()
        offset += name_len
        records, offset = _get8(data, offset)
        offset += 32
        accession = Path(name).stem
        wanted = by_accession.get(accession)
        if wanted is not None:
            seen.add(accession)
        pos = 0
        for _record in range(records):
            kind = data[offset]
            offset += 1
            delta, offset = _getv(data, offset)
            pos += delta
            if kind == 0:
                if wanted is not None and (pos + 1) in wanted:
                    found[accession][pos + 1] = chr(data[offset])
                offset += 1
                pos += 1
            elif kind == 1:
                run, offset = _getv(data, offset)
                pos += run
            else:
                raise RuntimeError(f"bad record type {kind}")
    return found, seen


def _read_varint(handle) -> int:
    value = shift = 0
    for _ in range(10):
        byte = handle.read(1)[0]
        value |= (byte & 127) << shift
        if not byte & 128:
            return value
        shift += 7
    raise ValueError("bad varint")


def _missing_runs() -> list[str]:
    cohort = {
        line.split()[0]
        for line in (ROOT / "outputs" / "stage2" / "cohort_accessions.tsv").read_text().splitlines()
        if line.strip()
    }
    matched = set(pd.read_csv(ROOT / "outputs" / "stage2" / "blocks_marin_rlc_plus_drug_loci.tsv", sep="\t")["accession"].astype(str))
    return sorted(cohort - matched)


def _marin() -> dict:
    local = ROOT / "masks" / "marin-rlc.bed"
    local_hash = sha256_file(local)
    attempts = []
    for url in MARIN_URLS:
        try:
            with urllib.request.urlopen(url, timeout=20) as response:
                body = response.read()
            attempts.append({"url": url, "status": getattr(response, "status", 200), "sha256": hashlib.sha256(body).hexdigest(), "bytes": len(body), "matches_local": hashlib.sha256(body).hexdigest() == local_hash})
        except Exception as exc:
            attempts.append({"url": url, "error": type(exc).__name__, "detail": str(exc)[:240]})
    return {"local_sha256": local_hash, "attempts": attempts}


def main() -> None:
    genome = load_genome(FASTA)
    loci = loci_from_feature_table(FT)
    table = _table_check(genome, loci)
    wgs = pq.read_table(WGS, columns=["UNIQUEID", "run_accession"]).to_pandas()
    if "UNIQUEID" not in wgs.columns:
        wgs = wgs.reset_index()
    accession_of = dict(zip(wgs["UNIQUEID"].astype(str), wgs["run_accession"].astype(str)))
    rng = random.Random(20261111)
    queries = _sample_queries(rng, loci, accession_of)
    found, seen = _archive_bases(queries)
    compared = []
    mismatches = []
    not_in_archive = 0
    for item in queries:
        if item["accession"] not in seen:
            not_in_archive += 1
            continue
        observed = found[item["accession"]].get(item["pos"])
        # Absent from the substitution list means the sample matches the reference.
        sample_base = (observed or genome[item["pos"] - 1]).upper()
        locus = loci[item["gene"]]
        derived = derived_genome_position(locus, item["gene_position"], item["codon_index"])
        ok = sample_base == item["alt"] and genome[item["pos"] - 1] == item["ref"] and derived == item["pos"]
        if len(compared) < 1000:
            compared.append(ok)
            if not ok and len(mismatches) < 20:
                mismatches.append({**item, "sample_base": sample_base, "derived": derived, "substitution_recorded": observed is not None})
    missing = _missing_runs()
    report = {
        "stamps": now_stamps(),
        "sealed_files_opened": False,
        "phenotype_columns_read": False,
        "decoded_fasta_written": False,
        "feature_table_genes": len(loci),
        "study_gene_snv_check": table,
        "fasta_crosscheck": {
            "seed": 20261111,
            "pairs_compared": len(compared),
            "agreed": int(sum(compared)),
            "mismatches": mismatches,
            "queries_whose_run_was_absent": not_in_archive,
            "agreement": None if not compared else sum(compared) / len(compared),
        },
        "runs_absent_from_archive": {
            "n": len(missing),
            "accessions": missing,
            "eligibility": "excluded from resistant-block counts",
            "bootstrap": "each absent run is its own block",
            "sensitivity": "a second bootstrap drops the absent runs",
        },
        "marin_bed": _marin(),
    }
    out = ROOT / "outputs" / "stage3" / "variant_positions.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({
        "table_checked": table["rows_checked"],
        "table_mismatches": len(table["mismatches"]),
        "fasta_compared": len(compared),
        "fasta_agreed": int(sum(compared)),
        "missing_runs": len(missing),
    }, indent=2))


if __name__ == "__main__":
    main()
