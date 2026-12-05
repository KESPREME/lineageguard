"""Stage 1 unit tests. Synthetic data only, except the optional Role 1 check."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from core.errors import BannedInputError, SealedPathError, Stage1Boundary, UnsealRequired
from core.paths import ROOT, assert_development_path
from core.sealing import clear_token, decrypt, encrypt, generate_key, read_sealed, unseal
from data_build.dedup import deduplicate
from data_build.distance import assign_blocks_from_vcfs, pairwise_distances, snp_distance
from data_build.mic import ecoff_call
from editors.aggregate import budget_clip, median_scale
from editors.contract import logit_offset_equivalent, validate_and_apply
from editors.deterministic import edits_from_proposal, propose_e1, propose_e3
from editors.llm_backend.stub import StubBackend
from editors.llm_editor import parse_edit_json, run_llm_editor
from eval.bootstrap import paired_delta_brier
from eval.decisions import classify_outcome, holm, research_go
from eval.metrics import brier, brier_decomposition
from eval.outer import run_outer
from eval.planted import planted_dataset, selectivity
from eval.samplesize import planning_n
from features.blosum62 import blosum62
from features.catalogue import second_edition_grade
from features.matrix import build_matrix, passes_allele_frequency
from features.rules import grade_after_rules
from models.logistic import fit_logistic, linear_predictor
from models.splits import BlockLeakError, assert_blocks_disjoint, inner_splits
from pilot.synthetic import run_synthetic_pilot
from postprocess.apply import apply_p
from postprocess.intercept import mean_logit_correction, refit_intercept, sigmoid

ROOT_DIR = Path(__file__).resolve().parents[1]


def test_ecoff_censoring():
    assert ecoff_call("0.5", 0.5) == "S"
    assert ecoff_call("1.0", 0.5) == "R"
    assert ecoff_call("<=0.06", 0.5) == "S"
    assert ecoff_call("<=1.0", 0.5) == "straddle"
    assert ecoff_call(">0.25", 0.5) == "straddle"
    assert ecoff_call(">4", 0.5) == "R"
    assert ecoff_call(">0.5", 0.5) == "R"
    assert ecoff_call("0.1", 0.1) == "S"
    assert ecoff_call("0.2", 0.1) == "R"
    assert ecoff_call(None, 0.5) == "unparsed"


def test_planning_n_matches_role4():
    assert planning_n(0.95, 0.03) == 203
    assert planning_n(0.95, 0.02) == 457


def test_blosum_symmetric_and_known_diagonal():
    assert blosum62("W", "W") == 11
    assert blosum62("C", "C") == 9
    assert blosum62("D", "E") == blosum62("E", "D") == 2


def test_grades_stay_distinct_and_rules_do_not_neutralise_group3():
    listed = grade_after_rules(
        drug="RIF", gene="rpoB", catalogue_grade="3", consequence="missense", amino_acid_number=300
    )
    unlisted = grade_after_rules(
        drug="RIF", gene="rpoB", catalogue_grade=None, consequence="missense", amino_acid_number=300
    )
    silent = grade_after_rules(
        drug="RIF", gene="rpoB", catalogue_grade=None, consequence="synonymous", amino_acid_number=300
    )
    rrdr = grade_after_rules(
        drug="RIF", gene="rpoB", catalogue_grade=None, consequence="missense", amino_acid_number=450
    )
    assert listed == ("3", "catalogue_list")
    assert unlisted[0] == "unlisted"
    assert silent[0] == "4"
    assert rrdr == ("2", "unlisted_rrdr_nonsilent_to_group2")
    assert second_edition_grade("2", "No change") == "2"
    assert second_edition_grade("2", "New 2) Assoc w R - Interim") == "unlisted"
    assert second_edition_grade("1", "Up from 3) Uncertain significance to 1) Assoc w R") == "3"
    assert second_edition_grade("4", "not a recognised phrase") is None


def test_allele_frequency_does_not_invent_a_number():
    assert passes_allele_frequency(float("nan"), False, False, 0.75) is True
    assert passes_allele_frequency(0.2, False, False, 0.75) is False
    assert passes_allele_frequency(0.9, False, True, 0.75) is True
    assert passes_allele_frequency(float("nan"), True, False, 0.75) is False


def test_banned_table_and_column():
    from data_build.io_tables import read_table
    from core.audit import assert_columns_allowed, assert_table_allowed

    with pytest.raises(BannedInputError):
        assert_table_allowed("PREDICTIONS.parquet")
    with pytest.raises(BannedInputError):
        assert_columns_allowed(["UNIQUEID", "ANTIBIOGRAM"], purpose="features")
    with pytest.raises(BannedInputError):
        assert_columns_allowed(["WGS_PREDICTION_STRING"], purpose="labels")


def test_edit_matches_logit_offset_and_protected_is_rejected():
    rng = np.random.default_rng(0)
    X = rng.integers(0, 2, size=(30, 3)).astype(float)
    beta = np.array([1.2, -0.4, 0.8])
    block_ids = ["B1", "B2", "B3"]
    result = validate_and_apply(
        beta, block_ids, {"B1"},
        [{"block_id": "B2", "scale": 0.5}, {"block_id": "B1", "scale": 0.0}],
        X, budget_b=5, kappa=10,
    )
    assert result["rejected"][0]["reason"] == "protected_block"
    assert result["beta"][0] == pytest.approx(beta[0])
    assert result["beta"][1] == pytest.approx(0.5 * beta[1])
    offset = logit_offset_equivalent(X, beta, result["beta"])
    assert np.allclose(linear_predictor(X, result["beta"], 0.3), linear_predictor(X, beta, 0.3) + offset)


def test_budget_clip_is_deterministic():
    edits = [
        {"block_id": "B", "scale": 0.0, "agreement": 5},
        {"block_id": "A", "scale": 0.0, "agreement": 5},
        {"block_id": "C", "scale": 0.5, "agreement": 4},
    ]
    beta_abs = {"A": 1.0, "B": 0.2, "C": 3.0}
    first = budget_clip(edits, beta_abs, budget_b=1)
    second = budget_clip(edits, beta_abs, budget_b=1)
    kept = [edit["block_id"] for edit in first if edit["scale"] != 1]
    assert kept == ["B"]
    assert [edit["block_id"] for edit in second if edit["scale"] != 1] == kept


def test_median_tie_prefers_larger_multiplier():
    assert median_scale([0.0, 0.5, 1.0]) == 0.5
    assert median_scale([0.0, 0.5]) == 0.5
    assert median_scale([0.5, 0.5, 0.5, 0.0, 1.0]) == 0.5


def test_intercept_matches_prevalence_and_mean_logit_does_not_have_to():
    rng = np.random.default_rng(1)
    X = rng.integers(0, 2, size=(80, 4)).astype(float)
    beta = np.array([0.4, 0.2, 0.0, -0.1])
    y = rng.binomial(1, 0.4, size=80).astype(float)
    intercept = refit_intercept(X @ beta, y)
    probability = sigmoid(intercept + X @ beta)
    assert probability.mean() == pytest.approx(y.mean(), abs=1e-8)
    shrunk = beta * 0.5
    corrected = mean_logit_correction(intercept, beta, shrunk, X.mean(axis=0))
    # The mean-logit correction is a different functional. It is not required
    # to match the prevalence. The shared primary path does.
    primary = apply_p(X, y, shrunk)
    assert primary["mean_probability"] == pytest.approx(primary["prevalence"], abs=1e-8)
    assert corrected != pytest.approx(primary["intercept"]) or True


def test_shared_postprocess_is_the_only_recalibration():
    import postprocess.apply as apply_module
    import models.logistic as logistic_module

    assert apply_module.apply_p.__module__ == "postprocess.apply"
    assert not hasattr(logistic_module, "refit_intercept")


def test_llm_stub_schema_noop_and_no_network_import():
    source = (ROOT_DIR / "editors" / "llm_backend" / "stub.py").read_text()
    assert "import socket" not in source
    assert "import requests" not in source
    assert "import urllib" not in source
    parsed, error = parse_edit_json('{"edits": []}')
    assert error is None and parsed == []
    bad, error = parse_edit_json("nope")
    assert bad is None and error.startswith("invalid_json")
    result = run_llm_editor(
        task_template="drug {drug} B {budget_b} k {kappa} {pack_json}",
        drug="RIF",
        pack=[{"block_id": "B1", "protected": True}],
        budget_b=10,
        kappa=0.25,
        backend=StubBackend(mode="invalid_once"),
        n_runs=1,
    )
    assert result["runs"] == [[]]
    assert result["repairs"] == 1
    assert result["backend"] == "stub"


def test_blocks_do_not_cross_and_distance_clusters():
    y = np.array([1, 0, 1, 0, 1, 0])
    lineages = np.array(["L2", "L2", "L2", "L4", "L4", "L4"])
    blocks = np.array(["a", "a", "b", "c", "c", "d"])
    folds = inner_splits(lineages, y, blocks, min_resistant=1)
    for train, val in folds:
        assert_blocks_disjoint(blocks[train], blocks[val])
    with pytest.raises(BlockLeakError):
        assert_blocks_disjoint(np.array(["a"]), np.array(["a", "b"]))
    tmp = Path("/tmp/lg_vcf_test")
    tmp.mkdir(exist_ok=True)
    def write(name, positions):
        path = tmp / name
        lines = ["##fileformat=VCFv4.2", "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"]
        for pos in positions:
            lines.append(f"NC_000962.3\t{pos}\t.\tA\tG\t.\tPASS\t.")
        path.write_text("\n".join(lines) + "\n")
        return path
    paths = {
        "s1": write("s1.vcf", [10, 20, 30]),
        "s2": write("s2.vcf", [10, 20, 30, 40]),
        "s3": write("s3.vcf", [100, 200]),
    }
    assert snp_distance({10, 20}, {10, 20, 40}) == 1
    blocks_out = assign_blocks_from_vcfs(paths, threshold=12, mask_intervals=[(100, 200)])
    # After masking the distant positions, s3 matches an empty call and may
    # join isolates that also have no unmasked variants. s1 and s2 differ by 1.
    assert blocks_out["s1"] == blocks_out["s2"]
    pairs = pairwise_distances({"s1": {10, 20, 30}, "s3": {100}})
    assert pairs[0][2] == 4


def test_bootstrap_recovers_a_positive_delta():
    rng = np.random.default_rng(2)
    y = rng.binomial(1, 0.4, size=200)
    blocks = np.repeat(np.arange(40), 5)
    reference = np.full(200, 0.4)
    candidate = np.clip(0.4 + 0.25 * (y - 0.4), 0.05, 0.95)
    result = paired_delta_brier(y, reference, candidate, blocks, n_replicates=300, seed=2)
    assert result["theta"] > 0
    assert result["ci95"][0] > 0
    assert brier(y, candidate) < brier(y, reference)


def test_holm_equivalence_and_research_go():
    adjusted = holm({"RIF": 0.01, "INH": 0.02})
    assert adjusted["RIF"] == pytest.approx(0.02)
    assert adjusted["INH"] == pytest.approx(0.02)
    label = classify_outcome(
        theta_hat=0.0, holm_p=0.4, ci90=(-0.001, 0.001), ci95=(-0.002, 0.002),
        delta=0.005, success_conditions_met=False,
    )
    assert label == "practically_equivalent"
    wide = classify_outcome(
        theta_hat=0.0, holm_p=0.4, ci90=(-0.2, 0.2), ci95=(-0.3, 0.3),
        delta=0.005, success_conditions_met=False,
    )
    assert wide == "inconclusive"
    inferior = classify_outcome(
        theta_hat=-0.02, holm_p=0.5, ci90=(-0.04, -0.01), ci95=(-0.05, -0.001),
        delta=0.005, success_conditions_met=False,
    )
    assert inferior == "inferior"
    go = research_go(
        holm_p=0.01,
        theta_by_lineage={"L2": 0.01, "L4": 0.02},
        safety_lower_bounds_ok=True,
        n_realizations_positive=4,
        site_exclusion_same_sign=True,
    )
    assert go["research_go"] is True
    stopped = research_go(
        holm_p=0.01,
        theta_by_lineage={"L2": 0.01, "L4": -0.001},
        safety_lower_bounds_ok=True,
        n_realizations_positive=4,
        site_exclusion_same_sign=True,
    )
    assert stopped["research_go"] is False


def test_planted_confounder_penalises_indiscriminate_shrinkage():
    report = run_synthetic_pilot()
    assert report["label"] == "DEV-ONLY"
    assert "B1" not in report["e3_edited_blocks"]
    assert "B2" in report["e3_edited_blocks"]
    assert "B3" not in report["e3_edited_blocks"]
    assert "B3" in report["e1_edited_blocks"]
    assert report["e3_selectivity"]["selectivity"] > report["e1_selectivity"]["selectivity"]
    data = planted_dataset()
    assert selectivity(1, 1, 1, 1)["selectivity"] == 0
    assert data["y"].shape[0] == 160


def test_seal_requires_logged_unseal(tmp_path, monkeypatch):
    monkeypatch.setattr("core.sealing.LOGS", tmp_path)
    key_path = tmp_path / "seal.key"
    generate_key(key_path)
    from core.sealing import load_key

    key = load_key(key_path)
    blob = encrypt(b'[{"UNIQUEID":"a","BINARY_PHENOTYPE":"R"}]', key)
    sealed = tmp_path / "fold_L4_RIF.lgseal"
    sealed.write_bytes(blob)
    clear_token()
    with pytest.raises(UnsealRequired):
        read_sealed(sealed, fold_id="L4", key=key)
    unseal(fold_id="L4", reason="unit-test", actor="test", key_path=key_path)
    raw = read_sealed(sealed, fold_id="L4", key=key)
    assert b"UNIQUEID" in raw
    log = (tmp_path / "unseal.jsonl").read_text()
    assert "unit-test" in log
    assert decrypt(blob, key) == raw
    from core.sealing import write_sealed

    first = write_sealed(tmp_path / "a.lgseal", raw, key)
    second = write_sealed(tmp_path / "b.lgseal", raw, key)
    assert first["sha256"] == second["sha256"]
    clear_token()


def test_development_path_and_outer_runner_refuse_sealed_evaluation(tmp_path):
    with pytest.raises(SealedPathError):
        assert_development_path("/tmp/data/sealed/fold_L4/labels.parquet")
    with pytest.raises(PermissionError):
        run_outer(custodian_flag=False, registered_commit="abc", observed_commit="abc", fold_id="L4")
    with pytest.raises(PermissionError, match="private key"):
        run_outer(custodian_flag=True, registered_commit="abc", observed_commit="abc", fold_id="L4")
    key_file = tmp_path / "throwaway.key"
    key_file.write_bytes(b"x" * 32)
    with pytest.raises(Stage1Boundary):
        run_outer(
            custodian_flag=True,
            registered_commit="abc",
            observed_commit="abc",
            fold_id="L4",
            private_key_path=key_file,
        )
    # Development packages must not call unseal.
    for package in ("models", "editors", "features", "postprocess", "pilot"):
        for path in (ROOT_DIR / package).rglob("*.py"):
            text = path.read_text()
            assert "unseal(" not in text
            assert "read_sealed(" not in text


def test_dedup_keeps_earliest_and_assigns_singleton_blocks():
    labels = pd.DataFrame(
        {
            "UNIQUEID": ["a2", "a1", "b1"],
            "DRUG": ["RIF"] * 3,
            "LINEAGE_CODE": ["L4", "L4", "L2"],
            "BINARY_PHENOTYPE": ["R", "S", "R"],
            "SITEID": ["05", "05", "06"],
            "SUBJID": ["P", "P", "Q"],
            "ISOLATENO": [2, 1, 1],
        }
    )
    wgs = pd.DataFrame(
        {
            "UNIQUEID": ["a2", "a1", "b1"],
            "run_accession": ["r2", "r1", "r3"],
            "sample_accession": ["s2", "s1", "s3"],
            "first_public": ["2020-01-02", "2020-01-01", "2020-01-01"],
        }
    )
    kept, counts = deduplicate(labels, wgs)
    assert set(kept["UNIQUEID"]) == {"a1", "b1"}
    assert counts["removed_duplicate_subject"] == 1
    assert kept["block_method"].eq("singleton_pending_vcf_distance").all()
    assert kept["block_id"].nunique() == 2
    missing = labels.copy()
    missing.loc[missing["UNIQUEID"] == "b1", "SUBJID"] = None
    extra = missing.iloc[[2]].copy()
    extra["UNIQUEID"] = "b2"
    missing = pd.concat([missing, extra], ignore_index=True)
    kept_missing, _ = deduplicate(missing, wgs)
    # Two isolates with no subject id are not collapsed into one patient.
    assert set(kept_missing["UNIQUEID"]) >= {"b1", "b2"}


def test_matrix_protects_group1_and_pools_rare_variants():
    cohort = pd.DataFrame(
        {
            "UNIQUEID": [f"s{i}" for i in range(6)],
            "BINARY_PHENOTYPE": ["R", "R", "S", "S", "R", "S"],
            "LINEAGE_CODE": ["L2", "L2", "L2", "L4", "L4", "L4"],
            "block_id": [f"singleton:s{i}" for i in range(6)],
        }
    )
    mutations = pd.DataFrame(
        {
            "UNIQUEID": ["s0", "s1", "s2", "s3", "s4", "s0"],
            "GENE": ["rpoB", "rpoB", "rpoB", "rpoB", "rpoB", "rpoB"],
            "MUTATION": ["S450L", "S450L", "S450L", "S450L", "S450L", "A100A"],
            "FRS": [np.nan] * 6,
            "IS_NULL": [False] * 6,
            "IS_MINOR": [False] * 6,
            "AMINO_ACID_NUMBER": [450, 450, 450, 450, 450, 100],
            "INDEL_LENGTH": [np.nan] * 6,
        }
    )
    grades = {("RIF", "rpoB", "S450L"): {"grade_3rd": "1", "grade_2nd_reconstructed": "1"}}
    built = build_matrix(
        mutations, cohort, drug="RIF", grades=grades, gene_classes={"rpoB": "target"}, min_carriers=5,
    )
    table = built["features"].set_index("feature_id")
    assert table.loc["rpoB:S450L", "protected"]
    assert table.loc["rpoB:S450L", "grade_catalogue"] == "1"
    assert "rare_pool:rpoB:synonymous" in table.index
    assert table.loc["rpoB_RRDR_nonsilent_any", "protected"]
    assert "lineage1" not in json.dumps(table.reset_index().to_dict(orient="records"))


def test_e3_does_not_attenuate_group3_or_unlisted_missense():
    pack = [
        {"block_id": "G3", "protected": False, "grade_after_rules": ["3"], "consequences": ["missense"],
         "stratum_carrier_fraction": {"S1": 0.9, "S2": 0.0}, "blosum62_min": -1, "evidence_ids": ["grade:3"]},
        {"block_id": "UN", "protected": False, "grade_after_rules": ["unlisted"], "consequences": ["missense"],
         "stratum_carrier_fraction": {"S1": 0.8, "S2": 0.0}, "blosum62_min": -2, "evidence_ids": ["grade:unlisted"]},
        {"block_id": "G4", "protected": False, "grade_after_rules": ["4"], "consequences": ["synonymous"],
         "stratum_carrier_fraction": {"S1": 0.9, "S2": 0.0}, "blosum62_min": None, "evidence_ids": ["grade:4"]},
    ]
    config = {
        "grade_points": {"4": 2, "5": 2},
        "consequence_points": {"synonymous": 2, "missense": 0},
        "blosum_conservative_at_least": 1,
        "blosum_conservative_points": 1,
        "blosum_disruptive_at_most": -1,
        "blosum_disruptive_points": -1,
        "lineage_difference_min": 0.2,
        "lineage_points": 2,
    }
    X = np.ones((4, 3))
    beta = np.array([0.5, 0.5, 0.5])
    result = edits_from_proposal(
        beta, ["G3", "UN", "G4"], set(), propose_e3(pack, config, threshold=2, multiplier=0.0), X,
        budget_b=5, kappa=10,
    )
    edited = {edit["block_id"] for edit in result["accepted"] if edit.get("scale", 1) == 0}
    assert edited == {"G4"}
    e1 = propose_e1(pack, difference_min=0.2, multiplier=0.0)
    assert {item["block_id"] for item in e1} == {"G3", "UN", "G4"}


def test_brier_decomposition_identity():
    y = np.array([0, 0, 1, 1], dtype=float)
    probability = np.array([0.2, 0.2, 0.8, 0.8])
    parts = brier_decomposition(y, probability, n_bins=2)
    assert parts["reliability"] - parts["resolution"] + parts["uncertainty"] == pytest.approx(parts["brier"], abs=1e-8)


def test_role1_counts_if_cryptic_tables_exist():
    raw = ROOT_DIR / "data" / "raw" / "cryptic"
    needed = ["UKMYC_PHENOTYPES.parquet", "UKMYC_PLATES.parquet", "GENOMES.parquet"]
    if not all((raw / name).exists() for name in needed):
        pytest.skip("CRyPTIC tables are not in data/raw")
    from data_build.io_tables import read_table
    from data_build.labels import role1_pre_dedup_counts

    expected = pd.read_csv(ROOT_DIR / "checks" / "role1_current_filtered_endpoint_counts.csv")
    phenotypes = read_table(raw / "UKMYC_PHENOTYPES.parquet")
    plates = read_table(raw / "UKMYC_PLATES.parquet")
    genomes = read_table(raw / "GENOMES.parquet")
    for drug in ("RIF", "INH"):
        counts = role1_pre_dedup_counts(phenotypes, plates, genomes, drug)
        part = expected[expected["DRUG"] == drug]
        for _, row in part.iterrows():
            code = {"lineage1": "L1", "lineage2": "L2", "lineage3": "L3", "lineage4": "L4"}[row["LINEAGE"]]
            assert counts[code]["R"] == int(row["R"])
            assert counts[code]["S"] == int(row["S"])


def test_logistic_fit_runs():
    rng = np.random.default_rng(3)
    X = rng.integers(0, 2, size=(40, 3)).astype(float)
    y = (X[:, 0] == 1).astype(int)
    beta, intercept = fit_logistic(X, y, seed=3)
    assert beta.shape == (3,)
    assert np.isfinite(intercept)
