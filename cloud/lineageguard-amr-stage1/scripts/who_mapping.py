"""Build the WHO to CRyPTIC position map and write the mapping report.

Genotype only. Phenotype columns are not read. This does not open a sealed file.
"""

from __future__ import annotations

import json
from pathlib import Path

import pyarrow.dataset as ds

from core.config import study_config
from core.hashing import sha256_file
from core.paths import RAW, ROOT
from core.timeutil import now_stamps
from features.catalogue import load_graded_list
from features.who_map import load_genome, loci_from_config, map_catalogue, summarise, token_grade_lookup

NAMED = (
    "inhA_c.-154G>A",
    "inhA_c.-777C>T",
    "inhA_c.-770T>A",
    "inhA_c.-770T>C",
    "inhA_c.-770T>G",
    "inhA_c.-778A>G",
    "inhA_c.-779G>T",
    "katG_c.-10A>C",
)


def main() -> None:
    config = study_config()
    loci = loci_from_config(config)
    genome = load_genome(RAW / "cryptic" / "NC_000962.3.fasta")
    catalogue = load_graded_list(RAW / "who" / "web_annex_b.bin")
    genes = list(loci)
    dataset = ds.dataset(RAW / "cryptic" / "MUTATIONS.parquet")
    table = dataset.to_table(
        columns=["UNIQUEID", "GENE", "MUTATION", "REF", "ALT", "IS_NULL"],
        filter=ds.field("GENE").isin(genes),
    )
    mutations = table.to_pandas()
    if "GENE" not in mutations.columns:
        mutations = mutations.reset_index()
    mapped = map_catalogue(catalogue, mutations, loci, genome)
    summary = summarise(mapped["rows"])
    lookup, conflicts = token_grade_lookup(mapped["rows"], catalogue)
    named = [row for row in mapped["rows"] if row["variant"] in NAMED and row["drug"] == "INH"]
    disagreements = [
        {
            "drug": row["drug"],
            "variant": row["variant"],
            "grade": row["grade"],
            "positions": row["positions"],
            "tokens": row["tokens"],
        }
        for row in mapped["rows"]
        if row["how"] == "amino_acid_name_position_disagrees"
    ]
    unmapped = [
        {
            "drug": row["drug"],
            "variant": row["variant"],
            "grade": row["grade"],
            "positions": row["positions"],
            "reason": row["reason"],
            "observed": row["observed"],
            "string_join_rows": row["string_join_rows"],
        }
        for row in mapped["rows"]
        if not row["mapped"]
    ]
    report = {
        "stamps": now_stamps(),
        "inputs": {
            "annex_b_sha256": sha256_file(RAW / "who" / "web_annex_b.bin"),
            "genome_sha256": sha256_file(RAW / "cryptic" / "NC_000962.3.fasta"),
            "mutations": "MUTATIONS.parquet columns UNIQUEID, GENE, MUTATION, REF, ALT, IS_NULL; study genes only",
            "phenotype_columns_read": False,
            "sealed_files_opened": False,
        },
        "definitions": {
            "join": "Genomic position plus genomic ref and alt. Minus-strand CRyPTIC REF/ALT are coding-orientation and are reverse-complemented. Indels are left-normalised on NC_000962.3. Protein rows use the reference codon and the WHO position set. Feature rows map to an aggregate rule name.",
            "string_join": "Retained as a cross-check. It is not the grade source.",
            "observed": "At least one non-null MUTATIONS row, any isolate, including minor calls. Null calls are excluded. Phenotype is not consulted.",
            "mapped": "A nucleotide or indel allele equals a CRyPTIC token, a protein row matches a codon under the position rule, or the row is a feature-level rule. If a protein row's position list does not meet the rule but the reference codon is the named amino acid and that token is in the table, the row is mapped as amino_acid_name_position_disagrees and listed.",
            "mixed_token_grade": "If one CRyPTIC mutation name is claimed by two WHO grades, the feature keeps the lower group number. The conflict is listed. This is what happens for fabG1 L203L: inhA_c.-154G>A (grade 1, the common ctg>cta allele) and inhA_c.-156C>T (grade 3, one ttg call) share the name.",
        },
        "summary": summary,
        "named_inhA_katG_checks": named,
        "position_disagreement_amino_acid_fallback": disagreements,
        "grade_conflicts": conflicts,
        "tokens_graded": len(lookup),
        "unmapped_rows": unmapped,
    }
    out = ROOT / "outputs" / "stage2" / "who_mapping_report.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(report, indent=2, default=str) + "\n", encoding="utf-8")
    # The lookup is large but deterministic. Keep it beside the report so the
    # pilot reads the same grades the report counted.
    grade_path = ROOT / "outputs" / "stage2" / "who_token_grades.json"
    grade_path.parent.mkdir(parents=True, exist_ok=True)
    serialised = {
        f"{drug}|{gene}|{mutation}": {
            "grade_3rd": record.get("grade_3rd"),
            "grade_2nd_reconstructed": record.get("grade_2nd_reconstructed"),
            "who_variant": record.get("who_variant"),
            "effect": record.get("effect"),
        }
        for (drug, gene, mutation), record in lookup.items()
    }
    grade_path.write_text(json.dumps(serialised, indent=2) + "\n", encoding="utf-8")
    print(
        json.dumps(
            {
                "wrote": str(out),
                "group12_unmapped_observed": len(summary["group12_unmapped_and_observed"]),
                "tokens_graded": len(lookup),
                "conflicts": len(conflicts),
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
