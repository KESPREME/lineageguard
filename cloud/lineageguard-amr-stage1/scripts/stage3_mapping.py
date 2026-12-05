"""Stage 3 WHO mapping report. Genotype only. No sealed file and no phenotype column."""

from __future__ import annotations

import json
import sys
from pathlib import Path

import pandas as pd
import pyarrow.dataset as ds

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from core.hashing import sha256_file  # noqa: E402
from core.paths import RAW  # noqa: E402
from core.timeutil import now_stamps  # noqa: E402
from features.alleles import cryptic_alleles  # noqa: E402
from features.catalogue import load_graded_list  # noqa: E402
from features.collisions import build_collision_index, resolve_collision  # noqa: E402
from features.who_map import load_genome, loci_from_config, map_catalogue, summarise, token_grade_lookup  # noqa: E402
from core.config import study_config  # noqa: E402

EXPECTED_RPOB = {
    "rpoB_p.Asp435Tyr": "1",
    "rpoB_p.Lys446Gln": "2",
    "rpoB_p.Gly442Glu": "2",
    "rpoB_p.Thr444Pro": "2",
    "rpoB_p.Asn437Tyr": "2",
    "rpoB_p.Gln436Asn": "2",
    "rpoB_p.Ser431Gly": "2",
}


def _l203l_counts(loci, genome, index) -> dict:
    source = pd.read_parquet(
        ROOT / "data" / "derived" / "folds" / "fold_L4" / "source" / "INH_labels.parquet",
        columns=["UNIQUEID"],
    )
    ids = set(source["UNIQUEID"].astype(str))
    table = ds.dataset(RAW / "cryptic" / "MUTATIONS.parquet").to_table(
        columns=["UNIQUEID", "GENE", "MUTATION", "REF", "ALT", "IS_NULL"],
        filter=(ds.field("GENE") == "fabG1") & (ds.field("MUTATION") == "L203L"),
    )
    frame = table.to_pandas()
    if "UNIQUEID" not in frame.columns:
        frame = frame.reset_index()
    frame = frame[frame["UNIQUEID"].astype(str).isin(ids) & ~frame["IS_NULL"].fillna(False).astype(bool)]
    counts: dict[str, set[str]] = {}
    unresolved = []
    for record in frame.itertuples(index=False):
        alleles = cryptic_alleles(
            genome,
            loci,
            gene="fabG1",
            mutation="L203L",
            ref=None if pd.isna(record.REF) else str(record.REF),
            alt=None if pd.isna(record.ALT) else str(record.ALT),
        )
        resolution = resolve_collision("INH", "fabG1", "L203L", [item.key() for item in alleles], index)
        key = "unresolved" if resolution is None or not resolution["resolved"] else resolution["feature_mutation"]
        counts.setdefault(key, set()).add(str(record.UNIQUEID))
        if key == "unresolved":
            unresolved.append(str(record.UNIQUEID))
    return {
        "source": "fold_L4 INH source UNIQUEID only; BINARY_PHENOTYPE was not read",
        "non_null_rows": int(len(frame)),
        "unique_ids": int(frame["UNIQUEID"].nunique()),
        "by_allele_unique_ids": {
            "c.609G>A": len(counts.get("c.609G>A", ())),
            "c.607C>T": len(counts.get("c.607C>T", ())),
            **{name: len(values) for name, values in sorted(counts.items()) if name not in {"c.609G>A", "c.607C>T"}},
        },
        "unresolved_ids_logged": len(unresolved),
    }


def main() -> None:
    config = study_config()
    loci = loci_from_config(config)
    genome = load_genome(RAW / "cryptic" / "NC_000962.3.fasta")
    catalogue = load_graded_list(RAW / "who" / "web_annex_b.bin")
    table = ds.dataset(RAW / "cryptic" / "MUTATIONS.parquet").to_table(
        columns=["UNIQUEID", "GENE", "MUTATION", "REF", "ALT", "IS_NULL"],
        filter=ds.field("GENE").isin(list(loci)),
    )
    mutations = table.to_pandas()
    if "GENE" not in mutations.columns:
        mutations = mutations.reset_index()
    mapped = map_catalogue(catalogue, mutations, loci, genome)
    summary = summarise(mapped["rows"])
    lookup, conflicts = token_grade_lookup(mapped["rows"], catalogue)
    index = build_collision_index(mapped["rows"], loci)
    name_only = [
        {
            "drug": row["drug"],
            "variant": row["variant"],
            "grade": row["grade"],
            "reference_codon": row.get("reference_codon"),
            "translated": row.get("translated"),
            "positions": row["positions"],
            "positions_in_codon": row.get("positions_in_codon"),
            "tokens": row["tokens"],
            "how": row["how"],
        }
        for row in mapped["rows"]
        if row.get("position_agreement") == "name_only_codon_verified"
    ]
    rpob = []
    for variant, grade in EXPECTED_RPOB.items():
        rows = [row for row in mapped["rows"] if row["drug"] == "RIF" and row["variant"] == variant]
        rpob.append(
            {
                "variant": variant,
                "expected_grade": grade,
                "observed_grade": None if not rows else rows[0]["grade"],
                "how": None if not rows else rows[0]["how"],
                "reference_codon": None if not rows else rows[0].get("reference_codon"),
                "positions_in_codon": None if not rows else rows[0].get("positions_in_codon"),
                "grade_matches": bool(rows) and rows[0]["grade"] == grade,
                "class_matches": bool(rows) and rows[0]["how"] == "amino_acid_level_match_codon_verified",
            }
        )
    l203 = index.get(("INH", "fabG1", "L203L"), [])
    report = {
        "stamps": now_stamps(),
        "sealed_files_opened": False,
        "phenotype_columns_read": False,
        "annex_b_sha256": sha256_file(RAW / "who" / "web_annex_b.bin"),
        "summary": summary,
        "name_only_codon_verified_rows": name_only,
        "name_only_codon_verified_count": len(name_only),
        "rpob_group12": rpob,
        "collision_index": {
            "|".join(key): value for key, value in index.items()
        },
        "l203l_claims": l203,
        "l203l_fold_L4_source_carriers": _l203l_counts(loci, genome, index),
        "grade_conflicts_before_split": conflicts,
        "tokens_graded_before_split": len(lookup),
    }
    out_dir = ROOT / "outputs" / "stage3"
    out_dir.mkdir(parents=True, exist_ok=True)
    path = out_dir / "mapping_fixes.json"
    path.write_text(json.dumps(report, indent=2, default=str) + "\n", encoding="utf-8")
    grades = {
        f"{drug}|{gene}|{mutation}": {
            "grade_3rd": record.get("grade_3rd"),
            "grade_2nd_reconstructed": record.get("grade_2nd_reconstructed"),
            "who_variant": record.get("who_variant"),
            "effect": record.get("effect"),
        }
        for (drug, gene, mutation), record in lookup.items()
    }
    # Allele-specific keys override the shared protein token for resolved calls.
    for key, claims in index.items():
        drug, gene, _mutation = key
        for claim in claims:
            grades[f"{drug}|{gene}|{claim['feature_mutation']}"] = {
                "grade_3rd": claim["grade"],
                "grade_2nd_reconstructed": None,
                "who_variant": claim["variant"],
                "effect": None,
            }
    (out_dir / "who_token_grades.json").write_text(json.dumps(grades, indent=2) + "\n", encoding="utf-8")
    (out_dir / "collision_index.json").write_text(
        json.dumps({"|".join(key): value for key, value in index.items()}, indent=2) + "\n",
        encoding="utf-8",
    )
    print(json.dumps({
        "name_only": len(name_only),
        "rpob_ok": all(item["grade_matches"] and item["class_matches"] for item in rpob),
        "l203l_claims": l203,
        "carriers": report["l203l_fold_L4_source_carriers"]["by_allele_unique_ids"],
        "group12_unmapped_observed": summary["group12_unmapped_and_observed"],
    }, indent=2))


if __name__ == "__main__":
    main()
