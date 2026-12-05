"""The external scorer reads genotypes and the locked models. No phenotype."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from core.paths import ROOT
from scripts.score_external import (
    decision_scores,
    feature_frame,
    load_models,
    main,
    normalize_mutation,
    read_genotypes,
)

LOCKED = ROOT / "outputs" / "studyH" / "locked"
MASK = ROOT / "outputs" / "studyH" / "O0" / "mask_cryptic.csv"
STRUCTURE = ROOT / "prereg" / "g_structure" / "AF-P9WNF9-F1_v6_residues.csv"


def test_mutation_grammar_matches_the_pilot_tokens():
    assert normalize_mutation("S266R") == "S266R"
    assert normalize_mutation("c-15t") == "c-15t"
    assert normalize_mutation("C-15T") == "c-15t"
    assert normalize_mutation("837_ins_ga") == "837_ins_ga"
    assert normalize_mutation("1292_del_tc") == "1292_del_tc"
    assert normalize_mutation("large_deletion") == "del_1.0"
    assert normalize_mutation("del_0.5") == "del_0.5"


def test_genome_id_stays_text(tmp_path):
    path = tmp_path / "genotypes.csv"
    path.write_text("genome_id,gene,mutation\n1773.40750,ethA,S266R\n1773.40750,fabG1,c-15t\n")
    frame = read_genotypes(path)
    assert frame["isolate_id"].tolist() == ["1773.40750", "1773.40750"]


def test_phenotype_column_writes_nothing(tmp_path):
    path = tmp_path / "genotypes.csv"
    path.write_text("isolate_id,calls,ETH\nERR1,none,R\n")
    out = tmp_path / "scores.csv"
    assert main([str(path), "--out", str(out)]) == 2
    assert not out.exists()


def test_sealed_path_is_refused():
    assert main(["/workspace/data/sealed/genotypes.csv"]) == 2


def test_locked_scores_and_stage1(tmp_path):
    path = tmp_path / "genotypes.csv"
    path.write_text(
        "\n".join(
            [
                "isolate_id,calls",
                "ERR_EMPTY,none",
                "ERR_MARKER,ethA S266R",
                "ERR_CLADE,ethA N345K",
                "ERR_STAGE1,\"fabG1 C-15T, mshA A187V\"",
                "ERR_FS,ethA 1292_del_tc",
                "ERR_DEL,ethA large_deletion",
                "ERR_LOW,ethA a-11g",
                "1773.40750,none",
            ]
        )
        + "\n"
    )
    out = tmp_path / "scores.csv"
    assert main([str(path), "--out", str(out), "--mask", str(MASK), "--model-dir", str(LOCKED)]) == 0
    scored = pd.read_csv(out, dtype={"isolate_id": str})
    assert scored["isolate_id"].tolist()[-1] == "1773.40750"
    by_id = scored.set_index("isolate_id")
    assert by_id.loc["ERR_EMPTY", "stage1"] == "rule_negative"
    assert by_id.loc["ERR_EMPTY", "n_feature_rows"] == 0
    assert by_id.loc["ERR_MARKER", "conv_nonsyn"] == 1
    assert by_id.loc["ERR_MARKER", "clade_nonsyn"] == 0
    assert by_id.loc["ERR_CLADE", "clade_nonsyn"] == 1
    assert by_id.loc["ERR_CLADE", "conv_nonsyn"] == 0
    assert by_id.loc["ERR_STAGE1", "stage1"] == "R"
    assert by_id.loc["ERR_STAGE1", "stage1_variants"] == "fabG1 c-15t"
    assert by_id.loc["ERR_STAGE1", "n_feature_rows"] == 0
    assert by_id.loc["ERR_FS", "stage1"] == "R"
    assert by_id.loc["ERR_FS", "lof"] == pytest.approx(1.0 - 431 / 489)
    assert by_id.loc["ERR_DEL", "stage1"] == "rule_negative"
    assert by_id.loc["ERR_DEL", "lof"] == 1.0
    assert by_id.loc["ERR_LOW", "n_promoter_snp"] == 1
    assert by_id.loc["ERR_LOW", "n_feature_rows"] == 0
    assert by_id.loc["ERR_LOW", "score_fitch"] == pytest.approx(by_id.loc["ERR_EMPTY", "score_fitch"])
    assert by_id.loc["ERR_MARKER", "score_fitch"] != pytest.approx(by_id.loc["ERR_EMPTY", "score_fitch"])
    payloads, meta = load_models(LOCKED)
    genotypes = read_genotypes(path)
    from features.studyg import EthCatalogue, load_structure

    catalogue = EthCatalogue.load(ROOT / "data" / "raw" / "who" / "web_annex_b.bin")
    structure = load_structure(STRUCTURE)
    design = feature_frame(genotypes, {"N345K"}, structure, catalogue.tokens)
    expected = decision_scores(payloads["fitch"], design)
    assert np.allclose(by_id["score_fitch"].to_numpy(), expected)
    assert float(by_id["tau"].iloc[0]) == meta["tau"]
    assert (by_id["stage2_fitch"] == (by_id["score_fitch"] >= by_id["tau"]).astype(int)).all()
    low = tmp_path / "low_frs.csv"
    low.write_text("isolate_id,gene,mutation,frs\nERR_AF,fabG1,c-15t,0.5\n")
    low_out = tmp_path / "low_scores.csv"
    assert main([str(low), "--out", str(low_out)]) == 0
    low_scored = pd.read_csv(low_out)
    assert low_scored.loc[0, "stage1"] == "R"
    assert low_scored.loc[0, "n_feature_rows"] == 0


def test_schema_mentions_the_pilot_tokens(capsys):
    assert main(["--schema"]) == 0
    text = capsys.readouterr().out
    assert "isolate_id,calls" in text
    assert "large_deletion" in text
    assert "phenotype" in text.lower() or "Phenotype" in text or "No other column" in text


def test_source_names_no_phenotype_table():
    text = Path("scripts/score_external.py").read_text()
    assert "UKMYC" not in text
    assert "PHENOTYPES" not in text
    assert "data/sealed" not in text
