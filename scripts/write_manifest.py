"""Hash the local public files and, when the network allows, check Zenodo.

This script does not modify raw files. If a file is missing it is recorded
as missing. It does not guess a checksum.
"""

from __future__ import annotations

import json
import sys
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from core.hashing import md5_file, sha256_file  # noqa: E402
from core.paths import MANIFESTS, RAW, ensure_dirs  # noqa: E402
from core.timeutil import now_stamps  # noqa: E402

FILES = [
    {
        "path": "cryptic/UKMYC_PHENOTYPES.parquet",
        "source": "CRyPTIC v3.4.1",
        "doi": "10.5281/zenodo.22128395",
        "licence_claimed_by_zenodo_record": "CC-BY-4.0",
    },
    {
        "path": "cryptic/UKMYC_PLATES.parquet",
        "source": "CRyPTIC v3.4.1",
        "doi": "10.5281/zenodo.22128395",
        "licence_claimed_by_zenodo_record": "CC-BY-4.0",
    },
    {
        "path": "cryptic/GENOMES.parquet",
        "source": "CRyPTIC v3.4.1",
        "doi": "10.5281/zenodo.22128395",
        "licence_claimed_by_zenodo_record": "CC-BY-4.0",
    },
    {
        "path": "cryptic/MUTATIONS.parquet",
        "source": "CRyPTIC v3.4.1",
        "doi": "10.5281/zenodo.22128395",
        "licence_claimed_by_zenodo_record": "CC-BY-4.0",
    },
    {
        "path": "cryptic/WGS_SAMPLES.parquet",
        "source": "CRyPTIC v3.4.1",
        "doi": "10.5281/zenodo.22128395",
        "licence_claimed_by_zenodo_record": "CC-BY-4.0",
    },
    {
        "path": "cryptic/DST_SAMPLES.parquet",
        "source": "CRyPTIC v3.4.1",
        "doi": "10.5281/zenodo.22128395",
        "licence_claimed_by_zenodo_record": "CC-BY-4.0",
    },
    {
        "path": "cryptic/DST_MEASUREMENTS.parquet",
        "source": "CRyPTIC v3.4.1",
        "doi": "10.5281/zenodo.22128395",
        "licence_claimed_by_zenodo_record": "CC-BY-4.0",
    },
    {
        "path": "cryptic/PLATE_LAYOUT.parquet",
        "source": "CRyPTIC v3.4.1",
        "doi": "10.5281/zenodo.22128395",
        "licence_claimed_by_zenodo_record": "CC-BY-4.0",
    },
    {
        "path": "cryptic/SITES.csv.gz",
        "source": "CRyPTIC v3.4.1",
        "doi": "10.5281/zenodo.22128395",
        "licence_claimed_by_zenodo_record": "CC-BY-4.0",
    },
    {
        "path": "cryptic/DRUG_CODES.csv.gz",
        "source": "CRyPTIC v3.4.1",
        "doi": "10.5281/zenodo.22128395",
        "licence_claimed_by_zenodo_record": "CC-BY-4.0",
    },
    {
        "path": "cryptic/NC_000962.3.fasta",
        "source": "CRyPTIC v3.4.1 bundle, H37Rv",
        "doi": "10.5281/zenodo.22128395",
        "licence_claimed_by_zenodo_record": "CC-BY-4.0",
    },
    {
        "path": "cryptic/RELEASE_NOTES.md",
        "source": "CRyPTIC v3.4.1",
        "doi": "10.5281/zenodo.22128395",
        "licence_claimed_by_zenodo_record": "CC-BY-4.0",
    },
    {
        "path": "cryptic/DATA_SCHEMA.pdf",
        "source": "CRyPTIC v3.4.1",
        "doi": "10.5281/zenodo.22128395",
        "licence_claimed_by_zenodo_record": "CC-BY-4.0",
    },
    {
        "path": "who/web_annex_b.bin",
        "source": "WHO catalogue 3rd edition Web Annex B, identified from the workbook README sheet",
        "publication": "https://www.who.int/publications/i/item/9789240124653",
        "related_handle_in_workbook": "https://iris.who.int/handle/10665/387952",
        "version": "third edition, Web Annex B",
        "filename": "B09960-eng.xlsx",
        "bitstream_url": "https://iris.who.int/bitstreams/c4bc1c9f-4f59-481d-aec3-bc1ee911499c/download",
        "bytes_expected": 40327701,
        "licence": "CC BY-NC-SA 3.0 IGO",
        "licence_source": "https://www.who.int/publications/i/item/9789240124653",
        "licence_note": "The workbook Copyright sheet is empty. The licence is the one stated on the publication page.",
        "redownload_sha256_matched_on": "2026-11-10",
    },
    {
        "path": "who/web_annex_c.bin",
        "source": "WHO catalogue 3rd edition Web Annex C",
        "publication": "https://www.who.int/publications/i/item/9789240124653",
        "filename": "B09961-eng.xlsx",
        "bitstream_url": "https://iris.who.int/bitstreams/2a68c6ec-3d79-4698-ae19-3b9165d2ef80/download",
        "bytes_expected": 6104070,
        "licence": "CC BY-NC-SA 3.0 IGO",
        "licence_source": "https://www.who.int/publications/i/item/9789240124653",
        "licence_note": "The workbook Copyright sheet is empty. The licence is the one stated on the publication page.",
        "redownload_sha256_matched_on": "2026-11-10",
    },
    {
        "path": "who/who3_main.pdf",
        "source": "WHO catalogue 3rd edition main document",
        "publication": "https://www.who.int/publications/i/item/9789240124653",
        "related_handle_in_annex": "https://iris.who.int/handle/10665/387952",
        "licence": "UNKNOWN",
        "bitstream_url": "UNKNOWN",
    },
    {
        "path": "pdb/5uhc.cif",
        "source": "RCSB PDB 5UHC",
        "url": "https://files.rcsb.org/download/5UHC.cif",
        "licence": "UNKNOWN",
    },
    {
        "path": "reference/AL123456.3.ft",
        "source": "GenBank AL123456.3 feature table",
        "url": "https://www.ncbi.nlm.nih.gov/sviewer/viewer.fcgi?id=AL123456.3&db=nuccore&report=genbank&format=text",
        "licence": "INSDC/GenBank",
    },
    {
        "path": "reference/NC_000962.3.gb",
        "source": "Local NC_000962.3 file. Size is checked; a 3.5 KB file is not a full GenBank record.",
        "url": "https://www.ncbi.nlm.nih.gov/nuccore/NC_000962.3",
        "licence": "INSDC/GenBank",
    },
]


def zenodo_files() -> dict:
    url = "https://zenodo.org/api/records/22128395"
    try:
        with urllib.request.urlopen(url, timeout=60) as response:
            payload = json.loads(response.read().decode("utf-8"))
    except Exception as exc:  # noqa: BLE001 — the manifest must record the failure, not invent metadata.
        return {"fetched": False, "error": f"{type(exc).__name__}: {exc}", "files": {}}
    files = {}
    for item in payload.get("files", []):
        files[item.get("key")] = {
            "size": item.get("size"),
            "checksum": item.get("checksum"),
            "links": item.get("links"),
        }
    return {
        "fetched": True,
        "doi": payload.get("doi"),
        "publication_date": (payload.get("metadata") or {}).get("publication_date"),
        "version": (payload.get("metadata") or {}).get("version"),
        "license": (payload.get("metadata") or {}).get("license"),
        "files": files,
    }


def main() -> None:
    ensure_dirs()
    stamps = now_stamps()
    remote = zenodo_files()
    rows = []
    for spec in FILES:
        path = RAW / spec["path"]
        row = dict(spec)
        row["exists"] = path.exists()
        if not path.exists():
            row["sha256"] = None
            row["md5"] = None
            row["bytes"] = None
            rows.append(row)
            continue
        row["bytes"] = path.stat().st_size
        row["sha256"] = sha256_file(path)
        row["md5"] = md5_file(path)
        key = path.name
        zenodo = remote.get("files", {}).get(key)
        if zenodo and zenodo.get("checksum"):
            claimed = str(zenodo["checksum"])
            claimed_md5 = claimed.split(":")[-1]
            row["zenodo_md5"] = claimed_md5
            row["md5_matches_zenodo"] = claimed_md5 == row["md5"]
            row["zenodo_bytes"] = zenodo.get("size")
        else:
            row["zenodo_md5"] = None
            row["md5_matches_zenodo"] = None
        rows.append(row)
        print(f"hashed {spec['path']} {row['bytes']}", flush=True)
    document = {
        "hashed_at_utc": stamps["utc"],
        "hashed_at_ist": stamps["ist"],
        "zenodo_api": {key: value for key, value in remote.items() if key != "files"},
        "files": rows,
        "not_downloaded": [
            "Per-isolate VCFs. Protocol distance blocking needs them. They are not in data/raw.",
            "VARIANTS table, if it is a separate Zenodo file. Stage 1 features use MUTATIONS.",
        ],
    }
    destination = MANIFESTS / "data_manifest.json"
    destination.write_text(json.dumps(document, indent=2), encoding="utf-8")
    print(f"wrote {destination}")


if __name__ == "__main__":
    main()
