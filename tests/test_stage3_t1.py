"""Amino-acid match class and the L203L split. Codon checks do not need phenotypes."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

import re

from features.alleles import Locus, parse_positions
from features.catalogue import load_graded_list
from features.collisions import build_collision_index, resolve_collision
from features.who_map import codon_check, load_genome

ROOT = Path(__file__).resolve().parents[1]
GENOME = ROOT / "data" / "raw" / "cryptic" / "NC_000962.3.fasta"
ANNEX = ROOT / "data" / "raw" / "who" / "web_annex_b.bin"

RPOB = Locus("rpoB", 759807, 763325, "+")
EXPECTED = {
    "rpoB_p.Asp435Tyr": ("1", "D", "GAC"),
    "rpoB_p.Lys446Gln": ("2", "K", "AAG"),
    "rpoB_p.Gly442Glu": ("2", "G", "GGG"),
    "rpoB_p.Thr444Pro": ("2", "T", "ACC"),
    "rpoB_p.Asn437Tyr": ("2", "N", "AAC"),
    "rpoB_p.Gln436Asn": ("2", "Q", "CAG"),
    "rpoB_p.Ser431Gly": ("2", "S", "AGC"),
}


def test_seven_rpob_rows_are_codon_verified_at_the_named_grades():
    if not GENOME.exists() or not ANNEX.exists():
        pytest.skip("public reference files are not on this machine")
    genome = load_genome(GENOME)
    catalogue = load_graded_list(ANNEX)
    for variant, (grade, amino, codon) in EXPECTED.items():
        rows = catalogue[catalogue["who_variant"] == variant]
        assert len(rows) == 1
        assert str(rows.iloc[0]["grade_3rd"]) == grade
        number = int(re.search(r"(\d+)", variant).group(1))
        check = codon_check(genome, RPOB, number, amino, parse_positions(rows.iloc[0]["genomic_position"]))
        assert check["reference_codon"] == codon
        assert check["verified"] is True


def test_l203l_resolves_by_genomic_allele_and_otherwise_keeps_grade_1():
    claims_rows = [
        {
            "drug": "INH",
            "variant": "inhA_c.-154G>A",
            "grade": "1",
            "positions": "1674048",
            "mapped": True,
            "feature_rule": None,
            "tokens": [{"gene": "fabG1", "mutation": "L203L", "rows": 1}],
        },
        {
            "drug": "INH",
            "variant": "inhA_c.-156C>T",
            "grade": "3",
            "positions": "1674046",
            "mapped": True,
            "feature_rule": None,
            "tokens": [{"gene": "fabG1", "mutation": "L203L", "rows": 1}],
        },
    ]
    loci = {"fabG1": Locus("fabG1", 1673440, 1674183, "+"), "inhA": Locus("inhA", 1674202, 1675011, "+")}
    index = build_collision_index(claims_rows, loci)
    grade1 = resolve_collision("INH", "fabG1", "L203L", [(1674048, "G", "A")], index)
    grade3 = resolve_collision("INH", "fabG1", "L203L", [(1674046, "C", "T")], index)
    unresolved = resolve_collision("INH", "fabG1", "L203L", [], index)
    assert grade1["resolved"] is True and grade1["feature_mutation"] == "c.609G>A" and grade1["grade"] == "1"
    assert grade3["resolved"] is True and grade3["feature_mutation"] == "c.607C>T" and grade3["grade"] == "3"
    assert unresolved["resolved"] is False and unresolved["grade"] == "1"


def test_mapping_report_records_the_seven_rows():
    path = ROOT / "outputs" / "stage3" / "mapping_fixes.json"
    if not path.exists():
        pytest.skip("mapping report has not been written")
    report = json.loads(path.read_text(encoding="utf-8"))
    by_name = {item["variant"]: item for item in report["rpob_group12"]}
    assert set(by_name) == set(EXPECTED)
    for variant, (grade, _amino, codon) in EXPECTED.items():
        assert by_name[variant]["observed_grade"] == grade
        assert by_name[variant]["class_matches"] is True
        assert by_name[variant]["reference_codon"] == codon
    carriers = report["l203l_fold_L4_source_carriers"]["by_allele_unique_ids"]
    assert carriers["c.609G>A"] == 90
    assert carriers["c.607C>T"] == 0
