"""Download the public CRyPTIC v3.4.1 tables used by Stage 1, if they are absent.

Files already present are left untouched. Per-isolate VCFs are not downloaded.
WHO and PDB files are not fetched here: their bitstream URLs are not pinned.
"""

from __future__ import annotations

import json
import sys
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from core.paths import RAW, ensure_dirs  # noqa: E402

ZENODO = "https://zenodo.org/api/records/22128395"
WANTED = {
    "UKMYC_PHENOTYPES.parquet",
    "UKMYC_PLATES.parquet",
    "GENOMES.parquet",
    "MUTATIONS.parquet",
    "WGS_SAMPLES.parquet",
    "DST_SAMPLES.parquet",
    "DST_MEASUREMENTS.parquet",
    "PLATE_LAYOUT.parquet",
    "SITES.csv.gz",
    "DRUG_CODES.csv.gz",
    "NC_000962.3.fasta",
    "RELEASE_NOTES.md",
    "DATA_SCHEMA.pdf",
}


def main() -> None:
    ensure_dirs()
    with urllib.request.urlopen(ZENODO, timeout=60) as response:
        record = json.loads(response.read().decode("utf-8"))
    destination = RAW / "cryptic"
    destination.mkdir(parents=True, exist_ok=True)
    for item in record.get("files", []):
        key = item.get("key")
        if key not in WANTED:
            continue
        path = destination / key
        link = (item.get("links") or {}).get("self")
        if path.exists():
            print(f"present {key} {path.stat().st_size}")
            continue
        if not link:
            print(f"missing URL for {key}")
            continue
        print(f"downloading {key}")
        urllib.request.urlretrieve(link, path)
        print(f"wrote {path} {path.stat().st_size}")


if __name__ == "__main__":
    main()
