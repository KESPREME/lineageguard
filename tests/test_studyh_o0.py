"""Unit checks for the Study H housekeeping code. No sealed file is read."""

import numpy as np
import pytest

from core.paths import assert_development_path
from eval.studyh_firth import firth_logit, one_sided_p
from eval.studyg_fit import expected_flags, operating_point
from features.studyh_tree import fitch_origins, parse_newick
from scripts.studyh_freeze import lineage_tau
from scripts.studyh_o0 import _stratum


def test_development_path_refuses_sealed():
    with pytest.raises(Exception):
        assert_development_path("/workspace/data/sealed/fold_L1/INH_labels.lgseal.age2")


def test_operating_point_hits_the_spend():
    scores = np.array([0.1, 0.4, 0.4, 0.4, 0.9])
    tau, fraction = operating_point(scores, 0.4)
    assert abs(expected_flags(scores, tau, fraction) / len(scores) - 0.4) < 1e-12


def test_strata_are_exclusive_and_named():
    assert _stratum(True, False, 1, 0, 0) == "1_marker_only"
    assert _stratum(True, True, 2, 0, 0) == "2_marker_plus_other"
    assert _stratum(False, False, 1, 0, 0) == "3_nonmarker_missense_only"
    assert _stratum(False, False, 0, 1, 0) == "4_lof_or_promoter"
    assert _stratum(False, False, 0, 0, 0) == "5_other"


def test_newick_accepts_support_and_branch_lengths():
    tree = parse_newick("((a:0.1,b:0.2)0.900:0.01,c:0.4);")
    assert set(tree.leaf_of) == {"a", "b", "c"}


def test_fitch_counts_one_clade_and_two_origins():
    tree = parse_newick("((a,b),(c,d));")
    order = sorted(tree.leaf_of)
    clade = np.array([[name in {"a", "b"}] for name in order])
    split = np.array([[name in {"a", "c"}] for name in order])
    both = np.column_stack([clade[:, 0], split[:, 0]])
    origins = fitch_origins(tree, both)
    assert origins.tolist() == [1, 2]


def test_tau_is_the_worst_lineage_quantile():
    scores = np.array([0.0, 1.0, 0.2, 0.8])
    lineage = np.array(["L1", "L1", "L2", "L2"])
    susceptible = np.array([True, True, True, True])
    # pad so every lineage key exists
    scores = np.concatenate([scores, [0.0, 0.0]])
    lineage = np.concatenate([lineage, ["L3", "L4"]])
    susceptible = np.concatenate([susceptible, [True, True]])
    tau, per = lineage_tau(scores, lineage, susceptible)
    assert tau == max(per.values())
    assert per["L1"] >= per["L3"]


def test_firth_stays_finite_under_separation():
    rng = np.random.default_rng(20261114)
    x = np.column_stack([np.ones(40), rng.normal(size=40)])
    y = np.array([0] * 20 + [1] * 20)
    x[:20, 1] -= 2
    x[20:, 1] += 2
    fit = firth_logit(x, y)
    assert fit["converged"]
    assert np.isfinite(fit["beta"]).all()
    assert one_sided_p(float(fit["beta"][1]), float(fit["se"][1])) < 0.025
