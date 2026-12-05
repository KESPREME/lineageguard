"""Label-free SNP blocks for the de-duplicated cohort.

Phenotypes are not read except for the fold_L4 source eligibility count,
which uses lineages L1–L3 only. The primary mask stays unset.
"""

from __future__ import annotations

import gzip
import hashlib
import json
import subprocess
import sys
from collections import Counter
from pathlib import Path

import pandas as pd
import pyarrow.parquet as pq

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from core.config import study_config  # noqa: E402
from core.paths import RAW  # noqa: E402
from core.timeutil import now_stamps  # noqa: E402
from data_build.folds import load_source  # noqa: E402
from data_build.masks import (  # noqa: E402
    drug_resistance_intervals,
    parse_bed,
    pe_ppe_and_repeats,
    union_intervals,
    write_bed,
)
from features.who_map import load_genome, loci_from_config  # noqa: E402


def _get8(buf: bytes, offset: int) -> tuple[int, int]:
    return int.from_bytes(buf[offset : offset + 8], "little"), offset + 8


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


def validate_samples(archive: Path, genome: str, embedded_digest: str, n_samples: int = 20) -> dict:
    """Reconstruct samples in memory and compare them with the embedded SHA-256.

    Nothing is written.
    """
    reference = genome.encode("ascii")
    checked = []
    with gzip.open(archive, "rb") as handle:
        blob = handle.read(64)
        # The rest is streamed per sample, but the header is inside the gzip.
    with gzip.open(archive, "rb") as handle:
        data = handle.read()
    offset = 0
    magic = data[offset : offset + 8]
    offset += 8
    version, offset = _get8(data, offset)
    length, offset = _get8(data, offset)
    digest = data[offset : offset + 32].hex()
    offset += 32
    _flags, offset = _get8(data, offset)
    count, offset = _get8(data, offset)
    if magic != b"CRYPTIC\x01" or version != 2:
        raise RuntimeError("archive header is not cryptic version 2")
    if digest != embedded_digest or length != len(reference):
        raise RuntimeError("archive reference digest does not match the FASTA")
    for index in range(min(n_samples, count)):
        name_len, offset = _getv(data, offset)
        name = data[offset : offset + name_len].decode()
        offset += name_len
        records, offset = _get8(data, offset)
        want = data[offset : offset + 32]
        offset += 32
        sequence = bytearray(reference)
        pos = 0
        for _ in range(records):
            kind = data[offset]
            offset += 1
            delta, offset = _getv(data, offset)
            pos += delta
            if kind == 0:
                sequence[pos] = data[offset]
                offset += 1
                pos += 1
            elif kind == 1:
                run, offset = _getv(data, offset)
                sequence[pos : pos + run] = b"N" * run
                pos += run
            else:
                raise RuntimeError(f"bad record type {kind}")
        got = hashlib.sha256(sequence).digest()
        checked.append({"name": name, "records": records, "sha256_matches": got == want})
        if got != want:
            break
    return {
        "archive_samples": count,
        "reference_length": length,
        "reference_digest_matches_fasta": True,
        "samples_checked": len(checked),
        "all_matched": all(item["sha256_matches"] for item in checked) and len(checked) == n_samples,
        "names": [item["name"] for item in checked],
    }


def _histogram(sizes: list[int]) -> dict:
    counts = Counter(sizes)
    ordered = sorted(sizes)
    if not ordered:
        return {"blocks": 0}
    return {
        "blocks": len(ordered),
        "isolates": int(sum(ordered)),
        "singletons": int(counts.get(1, 0)),
        "max": int(ordered[-1]),
        "median": float(ordered[len(ordered) // 2]),
        "size_counts": {str(size): int(count) for size, count in sorted(counts.items())},
    }


def _eligibility(blocks: pd.DataFrame, column: str) -> dict:
    """Resistant blocks inside fold_L4 source lineages. L4 phenotypes are not read."""
    out = {}
    slim = blocks[["accession", column]].copy()
    for drug in ("RIF", "INH"):
        source = load_source(drug, "L4")
        merged = source.merge(slim, left_on="run_accession", right_on="accession", how="left")
        per = {}
        for lineage, part in merged.groupby("LINEAGE_CODE"):
            resistant = part[part["BINARY_PHENOTYPE"] == "R"]
            joined = int(resistant["accession"].notna().sum()) if "accession" in resistant else 0
            ids = resistant[column].dropna()
            per[str(lineage)] = {
                "resistant_isolates": int(len(resistant)),
                "resistant_isolates_with_a_block": joined,
                "resistant_blocks": int(ids.nunique()),
                "meets_100_resistant_blocks": bool(ids.nunique() >= 100),
            }
        out[drug] = per
    return out


def _official_verify_five(archive: Path) -> dict:
    """Run the upstream decoder's verify path on the first five samples.

    The upstream tool has no sample limit and would hash every genome. A
    five-sample check is the tool's own verify loop, stopped once five
    samples have been accepted. It writes no FASTA.
    """
    plain = Path("/tmp/FASTA_FILES.encoded")
    if not plain.exists() or plain.stat().st_size != 618981193:
        return {"ran": False, "reason": "uncompressed archive was not ready"}
    binary = Path("/tmp/cryptic")
    if not binary.exists():
        return {"ran": False, "reason": "cryptic binary was not built"}
    reference = RAW / "cryptic" / "NC_000962.3.fasta"
    process = subprocess.Popen(
        [str(binary), "verify", "--reference", str(reference), "--input", str(plain)],
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
    )
    seen = ""
    reached = False
    try:
        while True:
            char = process.stdout.read(1)
            if not char:
                break
            seen += char
            if "verifying: 5/" in seen:
                reached = True
                process.terminate()
                break
            if len(seen) > 200000:
                break
    finally:
        process.wait(timeout=30)
    failed = "cryptic:" in seen and not reached
    return {
        "ran": True,
        "samples_accepted_before_stop": 5 if reached else None,
        "decoder_reported_an_error": failed,
        "note": "Stopped after five samples so the rest of the archive was not decoded.",
    }


def main() -> None:
    study = study_config()
    genome = load_genome(RAW / "cryptic" / "NC_000962.3.fasta")
    fasta_digest = hashlib.sha256(genome.encode("ascii")).hexdigest()
    archive = RAW / "cryptic" / "FASTA_FILES.encoded.gz"
    print("validating 20 samples", flush=True)
    validation = validate_samples(archive, genome, fasta_digest, 20)
    print(validation["all_matched"], validation["samples_checked"], flush=True)
    official = _official_verify_five(archive)

    frames = []
    for drug in ("RIF", "INH"):
        frame = pd.read_parquet(
            ROOT / "data" / "derived" / "cohort" / f"{drug}_dedup.parquet",
            columns=["UNIQUEID", "LINEAGE_CODE", "SUBLINEAGE", "run_accession"],
        )
        frame["drug"] = drug
        frames.append(frame)
    cohort = pd.concat(frames, ignore_index=True)
    # One row per sequencing run. Lineage is not a drug label.
    cohort = cohort.drop_duplicates("run_accession")
    work = ROOT / "outputs" / "stage2"
    work.mkdir(parents=True, exist_ok=True)
    cohort_path = work / "cohort_accessions.tsv"
    cohort_path.write_text(
        "".join(f"{row.run_accession} {row.LINEAGE_CODE}\n" for row in cohort.itertuples(index=False)),
        encoding="utf-8",
    )
    loci = loci_from_config(study)
    # loci_from_config returns Locus objects already.
    drug_iv = drug_resistance_intervals({name: locus for name, locus in loci.items()})
    rlc = parse_bed(ROOT / "masks" / "marin-rlc.bed")
    pe = pe_ppe_and_repeats(RAW / "reference" / "AL123456.3.ft")
    masks = {
        "marin_rlc_plus_drug_loci": union_intervals(rlc, drug_iv),
        "pe_ppe_repeats_plus_drug_loci": union_intervals(pe, drug_iv),
    }
    binary = ROOT / "data_build" / "snp_blocks"
    subprocess.check_call(["gcc", "-O2", "-o", str(binary), str(ROOT / "data_build" / "snp_blocks.c"), "-lz"])
    runs = {}
    for name, intervals in masks.items():
        bed = work / f"{name}.bed"
        write_bed(bed, intervals, header=name)
        out = work / f"blocks_{name}.tsv"
        meta = work / f"blocks_{name}.json"
        if out.exists() and meta.exists():
            runs[name] = {"tool": json.loads(meta.read_text(encoding="utf-8")), "tsv": str(out), "reused": True}
            print("reuse", name, flush=True)
            continue
        print("distance", name, "intervals", len(intervals), flush=True)
        result = subprocess.run(
            [str(binary), str(archive), str(cohort_path), str(bed), str(out), fasta_digest],
            check=True,
            capture_output=True,
            text=True,
        )
        tool = json.loads(result.stdout.strip().splitlines()[-1])
        meta.write_text(json.dumps(tool) + "\n", encoding="utf-8")
        runs[name] = {"tool": tool, "tsv": str(out)}
        print(runs[name]["tool"], flush=True)

    summaries = {}
    eligibility = {}
    for name in masks:
        table = pd.read_csv(work / f"blocks_{name}.tsv", sep="\t")
        by_lineage = {}
        for lineage, part in table.groupby("lineage"):
            by_lineage[str(lineage)] = {
                "threshold_5": _histogram(part.groupby("block_5").size().tolist()),
                "threshold_12": _histogram(part.groupby("block_12").size().tolist()),
                "threshold_25": _histogram(part.groupby("block_25").size().tolist()),
            }
        summaries[name] = by_lineage
        eligibility[name] = {
            "snp_5": _eligibility(table, "block_5"),
            "snp_12": _eligibility(table, "block_12"),
            "snp_25": _eligibility(table, "block_25"),
        }

    # Sub-lineage blocks are a sensitivity analysis, not the SNP blocks.
    sub_sizes = {}
    for lineage, part in cohort.groupby("LINEAGE_CODE"):
        labels = part["SUBLINEAGE"].fillna("SUBLINEAGE_MISSING").astype(str)
        # Missing sub-lineage is not evidence that two isolates match.
        sizes = []
        missing = int((labels == "SUBLINEAGE_MISSING").sum())
        known = labels[labels != "SUBLINEAGE_MISSING"]
        sizes.extend(known.value_counts().tolist())
        sizes.extend([1] * missing)
        sub_sizes[str(lineage)] = _histogram(sizes)
        sub_sizes[str(lineage)]["missing_sublineage_isolates_each_its_own_block"] = missing
    sub_blocks = cohort[["run_accession", "SUBLINEAGE", "LINEAGE_CODE"]].copy()
    sub_blocks["accession"] = sub_blocks["run_accession"]
    missing_ids = sub_blocks["SUBLINEAGE"].isna() | (sub_blocks["SUBLINEAGE"].astype(str).isin(["", "nan", "None"]))
    sub_blocks.loc[~missing_ids, "block_sub"] = sub_blocks.loc[~missing_ids, "SUBLINEAGE"].astype(str)
    sub_blocks.loc[missing_ids, "block_sub"] = ["missing-" + str(i) for i in range(int(missing_ids.sum()))]
    sub_eligibility = _eligibility(sub_blocks, "block_sub")

    variants = pq.ParquetFile(RAW / "cryptic" / "VARIANTS.parquet")
    schema = {field.name: str(field.type) for field in variants.schema_arrow}
    report = {
        "stamps": now_stamps(),
        "sealed_files_opened": False,
        "primary_mask": None,
        "primary_mask_note": "Unset. Open decision U5. Both masks below were computed. Neither is the study mask.",
        "fasta_archive_md5": "98a05d93a0aa1e7cd855e5de27c79613",
        "reference_sha256": fasta_digest,
        "validation_20": validation,
        "official_cryptic_verify_first_5": official,
        "masks": {name: {"intervals": len(intervals)} for name, intervals in masks.items()},
        "marin_rlc_source": {
            "file": "masks/marin-rlc.bed",
            "sha256": "bf6005f9c7798c489414e676fa1f0bec869cd711bf473a2034c09324e25cb4b6",
            "obtained_from": "https://github.com/mbhall88/MTB_masks marin-rlc.bed",
            "cited_by_that_repository": "https://doi.org/10.1093/bioinformatics/btac023 additional file 13",
            "journal_supplement_downloaded_directly": False,
        },
        "tool": runs,
        "block_sizes_genotype_only": summaries,
        "pseudo_target_eligibility_fold_L4_source_only": eligibility,
        "sublineage_blocks": {
            "definition": "GENOMES.SUBLINEAGE. Isolates with no sub-lineage are each their own block.",
            "sizes_genotype_only": sub_sizes,
            "eligibility_fold_L4_source_only": sub_eligibility,
        },
        "variants_parquet": {
            "md5": "45dcd2628e147f90391fb37cdebb845b",
            "rows": variants.metadata.num_rows,
            "row_groups": variants.num_row_groups,
            "columns": schema,
        },
        "distance_definition": "A site counts when both samples are not N and the bases differ. The search stops after 40 differences, so every pair at or below 25 SNPs was counted exactly. N treated as the reference would overstate the distance; that prefilter was not used.",
        "cohort_runs": int(len(cohort)),
    }
    path = work / "distance_report.json"
    path.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(path)


if __name__ == "__main__":
    main()
