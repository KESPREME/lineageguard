"""Whitelist and the genomic WHO join. These tests use local public files."""

from __future__ import annotations

from pathlib import Path

import pandas as pd
import pyarrow.dataset as ds
import pytest

from features.alleles import Locus, c_to_genome, cryptic_alleles, who_snv_allele
from features.catalogue import load_graded_list
from features.consequence import consequence, is_confident_call
from features.whitelist import forbidden_names, is_forbidden_name
from features.who_map import load_genome, map_catalogue

ROOT = Path(__file__).resolve().parents[1]
ANNEX = ROOT / "data" / "raw" / "who" / "web_annex_b.bin"
GENOME = ROOT / "data" / "raw" / "cryptic" / "NC_000962.3.fasta"
MUTATIONS = ROOT / "data" / "raw" / "cryptic" / "MUTATIONS.parquet"

LOCI = {
    "fabG1": Locus("fabG1", 1673440, 1674183, "+"),
    "inhA": Locus("inhA", 1674202, 1675011, "+"),
    "katG": Locus("katG", 2153889, 2156111, "-"),
    "rpoB": Locus("rpoB", 759807, 763325, "+"),
}


def test_forbidden_who_column_names():
    banned = [
        "lineage_1",
        "SOLO_R",
        "Sens",
        "Spec",
        "PPV",
        "OR_SOLO",
        "present_R",
        "absent_S",
        "count",
        "NoPheno_count",
        "R_Den",
        "Frequency",
    ]
    assert forbidden_names(banned) == sorted(banned)
    assert not is_forbidden_name("FINAL CONFIDENCE GRADING")
    assert not is_forbidden_name("genomic position")
    assert not is_forbidden_name("variant")


def test_prompt_refuses_a_forbidden_column():
    from editors.llm_editor import render_prompt

    with pytest.raises(ValueError, match="forbidden"):
        render_prompt(
            "pack {pack_json}",
            drug="INH",
            budget_b=10,
            kappa=0.25,
            pack=[{"block_id": "B1", "SOLO_R": 1}],
        )


def test_stage1_feature_table_has_no_forbidden_columns():
    path = ROOT / "data" / "derived" / "features" / "fold_L4" / "INH" / "feature_table.parquet"
    if not path.exists():
        pytest.skip("Stage 1 feature table is not on this machine")
    frame = pd.read_parquet(path)
    assert forbidden_names(frame.columns) == []


def test_promoter_tokens_of_every_reference_base_are_calls():
    for token in ("c-15t", "g-17t", "t-8c", "t-8a", "a-10c", "a-16g"):
        assert is_confident_call(token)
        assert consequence(token) == "promoter"
    assert not is_confident_call("c-15z")
    assert not is_confident_call("x-15t")


def test_named_upstream_coordinates():
    inha = LOCI["inhA"]
    fab = LOCI["fabG1"]
    katg = LOCI["katG"]
    assert c_to_genome(inha, -154) == 1674048
    assert c_to_genome(inha, -777) == 1673425
    assert c_to_genome(inha, -770) == 1673432
    assert c_to_genome(inha, -778) == 1673424
    assert c_to_genome(inha, -779) == 1673423
    assert c_to_genome(fab, -15) == 1673425
    assert c_to_genome(fab, 609) == 1674048  # third base of codon 203
    assert c_to_genome(katg, -10) == 2156121


def test_position_join_of_the_named_variants():
    if not (ANNEX.exists() and GENOME.exists() and MUTATIONS.exists()):
        pytest.skip("public inputs are not on this machine")
    genome = load_genome(GENOME)
    catalogue = load_graded_list(ANNEX, drugs=("INH",))
    named = {
        "inhA_c.-154G>A",
        "inhA_c.-777C>T",
        "inhA_c.-770T>A",
        "inhA_c.-770T>C",
        "inhA_c.-770T>G",
        "inhA_c.-778A>G",
        "inhA_c.-779G>T",
        "katG_c.-10A>C",
    }
    catalogue = catalogue[catalogue["who_variant"].isin(named)]
    dataset = ds.dataset(MUTATIONS)
    table = dataset.to_table(
        columns=["UNIQUEID", "GENE", "MUTATION", "REF", "ALT", "IS_NULL"],
        filter=ds.field("GENE").isin(["fabG1", "inhA", "katG"]),
    )
    mutations = table.to_pandas()
    mapped = map_catalogue(catalogue, mutations, LOCI, genome)
    by_variant = {row["variant"]: row for row in mapped["rows"]}
    expected = {
        "inhA_c.-154G>A": ("fabG1", "L203L"),
        "inhA_c.-777C>T": ("fabG1", "c-15t"),
        "inhA_c.-770T>A": ("fabG1", "t-8a"),
        "inhA_c.-770T>C": ("fabG1", "t-8c"),
        "inhA_c.-770T>G": ("fabG1", "t-8g"),
        "inhA_c.-778A>G": ("fabG1", "a-16g"),
        "inhA_c.-779G>T": ("fabG1", "g-17t"),
        "katG_c.-10A>C": ("katG", "a-10c"),
    }
    for variant, token in expected.items():
        row = by_variant[variant]
        assert row["mapped"], (variant, row["reason"])
        got = {(item["gene"], item["mutation"]) for item in row["tokens"]}
        assert token in got, (variant, got)
        # inhA upstream bases are stored under fabG1, so the WHO gene name
        # still misses. katG_c.-10A>C is already the CRyPTIC token a-10c.
        if variant == "katG_c.-10A>C":
            assert row["string_join_rows"] > 0
        else:
            assert row["string_join_rows"] == 0


def test_l203l_keeps_the_grade1_allele_when_a_second_allele_disagrees():
    if not (ANNEX.exists() and GENOME.exists() and MUTATIONS.exists()):
        pytest.skip("public inputs are not on this machine")
    genome = load_genome(GENOME)
    catalogue = load_graded_list(ANNEX, drugs=("INH",))
    catalogue = catalogue[catalogue["who_variant"].isin(["inhA_c.-154G>A", "inhA_c.-156C>T"])]
    dataset = ds.dataset(MUTATIONS)
    table = dataset.to_table(
        columns=["UNIQUEID", "GENE", "MUTATION", "REF", "ALT", "IS_NULL"],
        filter=ds.field("GENE").isin(["fabG1"]),
    )
    from features.who_map import token_grade_lookup

    mapped = map_catalogue(catalogue, table.to_pandas(), LOCI, genome)
    lookup, conflicts = token_grade_lookup(mapped["rows"], catalogue)
    assert ("INH", "fabG1", "L203L") in lookup
    assert lookup[("INH", "fabG1", "L203L")]["grade_3rd"] == "1"
    assert conflicts and conflicts[0]["grades"] == ["1", "3"]


def test_cryptic_and_who_alleles_agree_on_L203L_and_katG_upstream():
    if not GENOME.exists():
        pytest.skip("reference fasta is not on this machine")
    genome = load_genome(GENOME)
    l203 = cryptic_alleles(genome, LOCI, gene="fabG1", mutation="L203L", ref="ctg", alt="cta")
    who = who_snv_allele(LOCI, "inhA_c.-154G>A", 1674048)
    assert [item.key() for item in l203] == [who.key()]
    kat = cryptic_alleles(genome, LOCI, gene="katG", mutation="a-10c", ref="a", alt="c")
    who_kat = who_snv_allele(LOCI, "katG_c.-10A>C", 2156121)
    assert [item.key() for item in kat] == [who_kat.key()]
    assert genome[2156120] == who_kat.ref
