"""Unit tests for PLAN_v6.0 components. No Kp/Sa phenotype use except E. coli Yu labels already used by v5.1 tests."""
import os, sys, math, tempfile
from pathlib import Path
import numpy as np

ROOT = Path("/workspace/lineageguard/al_redesign/lgal")
sys.path.insert(0, str(ROOT))
FIX = Path(__file__).parent / "fixtures"

from lgal.amrfinder_parse import (AMRFINDER_TSV_HEADER, header_ok, parse_kept_rows,
                                 feature_units_from_rows, disrupt_gene, keep_row)
from lgal.catalogue_lists import (row_matches, triggers_guard, q_from_c, lists,
                                  family_lists_for, write_catalogue_lists, N_ELIGIBLE_V6)
from lgal.seeds import (split_seed, inner_split_seed, assert_eval_rng_distinct,
                        ARM_NAMES, EVAL_SEEDS, arm_rng_seed)
from lgal.stats_v6 import (primary_iut, pair_iut_p, holm, labels_to_target,
                           paired_t_onesided, nadeau_bengio_t, T_CRIT_59)
from lgal import acquire
from lgal.config import DEFAULT as cfg
from lgal.data import PairData
from lgal.features import FeatureBuilder
from lgal.split import grouped_split


def test_header_constant_matches_fixture():
    assert len(AMRFINDER_TSV_HEADER) == 23
    assert header_ok(FIX / "sample.tsv")
    assert header_ok(FIX / "empty.tsv")
    assert not header_ok(FIX / "bad_header.tsv")
    # empty TSV is a valid 0-hit table
    assert list(parse_kept_rows(FIX / "empty.tsv")) == []


def test_row_filter_and_disrupt_collapse():
    rows = list(parse_kept_rows(FIX / "sample.tsv"))
    syms = [r["symbol"] for r in rows]
    assert "tet(A)" not in syms  # INTERNAL_STOP dropped
    assert "foo" not in syms     # plus-scope dropped
    assert "erm(C)" in syms      # PARTIAL_CONTIG_ENDX kept
    assert "blaCTX-M-15" in syms and "blaCMY-2" in syms
    units = feature_units_from_rows(rows)
    assert "ompK35_DISRUPT" in units
    assert "ompK35_E42RfsTer47" not in units
    assert disrupt_gene("ramR_Y59_M133del") == "ramR"


def test_family_lists_and_matching():
    L = lists()
    assert "blaCMY" in L["F_AmpC"] and "blaDHA" in L["F_AmpC"]
    assert "blaBIL" not in L["F_AmpC"]  # not a node in this DB
    assert "blaOXA-1_fam" in L["F_OXA1"]
    assert "armA" in L["G_rmt"] and "rmtC" in L["G_rmt"]
    # cefepime: CTX-M yes, AmpC no
    assert row_matches("kp", "cefepime", "blaCTX-M-15", "CEPHALOSPORIN")
    assert not row_matches("kp", "cefepime", "blaCMY-2", "CEPHALOSPORIN")
    assert row_matches("kp", "cefoxitin", "blaCMY-2", "CEPHALOSPORIN")
    assert not row_matches("kp", "cefoxitin", "blaCTX-M-15", "CEPHALOSPORIN")
    assert row_matches("kp", "imipenem", "ompK35_DISRUPT", "CARBAPENEM") or row_matches("kp", "imipenem", "x", "CARBAPENEM")
    # rmt not counted in c_d for amikacin
    assert not row_matches("kp", "amikacin", "rmtC", "AMINOGLYCOSIDE")
    assert triggers_guard("kp", "amikacin", "rmtC", "AMINOGLYCOSIDE")
    # armA: GENTAMICIN token counts for gentamicin; guard for amikacin
    assert row_matches("kp", "gentamicin", "armA", "GENTAMICIN")
    assert not row_matches("kp", "amikacin", "armA", "GENTAMICIN")
    assert triggers_guard("kp", "amikacin", "armA", "GENTAMICIN")
    assert abs(q_from_c(0) - 0.0) < 1e-12
    assert abs(q_from_c(1) - 0.5) < 1e-12
    assert abs(q_from_c(2) - 0.75) < 1e-12
    hits, how = family_lists_for("gyrA_S84L")
    assert how == "unmapped" and hits == []
    path, h, counts = write_catalogue_lists(FIX / "catalogue_lists.tsv")
    assert len(h) == 64 and counts["F_AmpC"] >= 60 and counts["IR_TEM/SHV"] == 60


def test_split_seeds_and_rng_distinct():
    a = split_seed("kp", "amikacin", "clade_1", 101)
    b = split_seed("kp", "gentamicin", "clade_1", 101)
    assert a != b  # salted by drug
    assert a == split_seed("kp", "amikacin", "clade_1", 101)
    assert inner_split_seed("kp", "amikacin", "clade_1", 101) != a
    n = assert_eval_rng_distinct()
    assert n == 7 * 60


def test_b1s_sort_and_ppld_update():
    ids = ["c", "a", "b"]
    # distances such that order matters if unsorted
    D = np.array([[0, 1, 0.1], [1, 0, 1], [0.1, 1, 0]], float)
    lab, ns, eh = acquire.b1s_strata(ids, D, k=2)
    assert ns >= 1 and eh > 0
    # re-run with same ids, same labels
    lab2, ns2, _ = acquire.b1s_strata(ids, D, k=2)
    assert np.array_equal(lab, lab2)
    rng = np.random.default_rng(0)
    A = np.zeros(3, bool)
    pick = acquire.select_b1s(rng, lab, A, 2)
    assert len(pick) == 2 and len(set(pick)) == 2
    # PPLD: U? uses uncertainty, not |p-q| with q=0
    p = np.array([0.95, 0.05, 0.5])
    q = np.array([0.0, 0.0, 0.0])
    K = np.array(["U?", "U?", "U?"], object)
    d = acquire.ppld_delta(p, q, K)
    assert abs(d[0] - 0.10) < 1e-9  # 2*min(0.95,0.05)=0.1, not |0.95-0|
    assert abs(d[2] - 1.0) < 1e-9
    labels = np.array([1, 1, 2])
    rng = np.random.default_rng(1)
    ch = acquire.select_ppld(rng, p, q, K, labels, np.zeros(3, bool), 2)
    assert len(ch) == 2


def test_stats_iut_and_censor():
    # synthetic: all means 0.03, se small
    D = {s: {b: 0.03 + 0.001 * (s % 3) for b in ["B1_random", "B1s_stratrandom", "B3_margin", "B6_typiclust"]}
         for s in range(2001, 2061)}
    out = primary_iut(D)
    assert out["met"] and out["outcome"] == "met"
    assert abs(T_CRIT_59 - 1.671) < 0.002
    assert pair_iut_p(dict(B1=0.01, B3=0.04)) == 0.04
    h = holm({"p1": 0.01, "p2": 0.04, "p3": 0.20}, alpha=0.05)
    assert h["p1"] is True and h["p3"] is False
    L, cen = labels_to_target({0: 0.1, 10: 0.4, 20: 0.8, 30: 0.9, 40: 0.95, 50: 1.0}, 1.0)
    assert L == 30 and cen is False
    L, cen = labels_to_target({0: 0.1, 10: 0.2, 20: 0.3, 30: 0.4, 40: 0.5, 50: 0.6}, 1.0)
    assert L == 60 and cen is True
    L, cen = labels_to_target({0: 0.0}, 0.0)
    assert L is None


def test_v6_feature_path_no_keyword_protection_and_no_test_leak():
    pair = PairData("ciprofloxacin")
    n = len(pair.y)
    pair.amr = np.zeros((n, 2), dtype=np.uint8)
    pair.amr[:, 0] = 1
    pair.amr_names = ["dummy_A", "dummy_B"]
    clades = pair.clade_list(min_n=cfg.min_pool)
    assert len(clades) >= 2
    held, others = clades[0], clades[1:]
    idx = np.arange(n)
    src = idx[pair.mask(others)]; held_idx = idx[pair.mask([held])]
    pool_rel, test_rel = grouped_split(pair.snp[held_idx], cfg.test_frac, seed=3)
    pool, test = held_idx[pool_rel], held_idx[test_rel]
    fb = FeatureBuilder(pair, 200, 200).fit(src)
    test_ids = set(np.asarray(pair.genome_ids)[test].tolist())
    assert test_ids.isdisjoint(fb.selected_ids())
    X = fb.transform(src)
    # AMR block is the leading columns and is never dropped
    assert X.shape[1] == 2 + 200 + 200
    assert np.all(X[:, 0] == 1)


def test_empty_amr_transform():
    pair = PairData("ciprofloxacin")
    n = 10
    # don't mutate global pair size; just check FeatureBuilder on a tiny fake by using first 10 via fit
    pair.amr = np.zeros((len(pair.y), 0), dtype=np.uint8)
    pair.amr_names = []
    idx = np.arange(min(80, len(pair.y)))
    fb = FeatureBuilder(pair, 50, 50).fit(idx)
    X = fb.transform(idx)
    assert X.shape == (len(idx), 0 + 50 + 50)
