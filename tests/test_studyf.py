"""Synthetic checks for the Study F rule, weights, and operating point."""

import numpy as np

from eval.studyf import (
    clade_marker,
    fisher_catalogued,
    operating_point,
    rule_specificity,
    safe_auroc,
    truncation_weight,
)
from features.alleles import Locus
from features.catalogue import canonical_cryptic_key
from features.consequence import coding_codon, consequence, is_confident_call
from features.cryptic_key import call_matches_classified, classify_who_variant

_LOCI = {
    "inhA": Locus("inhA", 1674202, 1675011, "+"),
    "fabG1": Locus("fabG1", 1673440, 1674183, "+"),
    "ethA": Locus("ethA", 4326004, 4327473, "-"),
}


def test_fisher_requires_five_carriers_and_enrichment():
    assert fisher_catalogued(10, 10, 200, 20)
    assert not fisher_catalogued(4, 4, 200, 20)
    assert not fisher_catalogued(10, 1, 200, 20)


def test_clade_filter_ignores_small_groups_and_labels():
    assert clade_marker(95, 100, 2, 500)
    assert not clade_marker(19, 19, 0, 500)
    assert not clade_marker(50, 100, 40, 100)


def test_truncation_weight():
    assert truncation_weight(None, 100, start_loss=True) == 1.0
    assert abs(truncation_weight(1, 100) - 0.99) < 1e-12
    assert truncation_weight(100, 100) == 0.0


def test_operating_point_holds_the_rule_specificity():
    y = np.array([1, 1, 1, 0, 0, 0, 0])
    scores = np.array([0.9, 0.8, 0.2, 0.7, 0.1, 0.05, 0.01])
    rule = np.array([1, 1, 0, 1, 0, 0, 0])
    minimum = rule_specificity(y, rule)
    point = operating_point(y, scores, minimum)
    assert point["specificity"] >= minimum - 1e-12
    assert point["sensitivity"] == 1.0
    assert safe_auroc(y, scores) > 0.5


def test_very_major_error_uses_all_resistant_isolates():
    y = np.array([1, 1, 0, 0])
    scores = np.array([0.2, 0.9, 0.4, 0.05])
    point = operating_point(y, scores, 1.0)
    assert point["very_major_error"] == 0.5
    assert point["major_error"] == 0.0


def test_ambiguous_x_codon_is_not_a_stop():
    assert not is_confident_call("N114X")
    assert consequence("N114X") == "other"
    assert is_confident_call("1343_del_a")
    assert consequence("1343_del_a") == "frameshift"


def test_promoter_key_keeps_the_reference_base():
    assert canonical_cryptic_key("ethA_c.-7T>C") == ("ethA", "t-7c")
    assert canonical_cryptic_key("inhA_c.-777C>T") == ("inhA", "c-777t")


def test_indel_codon_uses_the_coding_coordinate():
    assert coding_codon("1343_del_a", None) == 448
    assert coding_codon("-8_ins_t", None) is None
    assert coding_codon("S266R", None) == 266
    assert coding_codon("1343_del_a", 10) == 10


def test_inha_upstream_is_named_on_fabg1_and_a_stop_is_a_codon():
    assert classify_who_variant("inhA_c.-777C>T", _LOCI)["token"] == ("fabG1", "c-15t")
    assert classify_who_variant("inhA_c.-770T>A", _LOCI)["token"] == ("fabG1", "t-8a")
    assert classify_who_variant("ethA_c.-7T>C", _LOCI)["token"] == ("ethA", "t-7c")
    stop = classify_who_variant("ethA_p.Cys131Ter", _LOCI)
    assert stop["token"] is None
    assert stop["ter_codon"] == ("ethA", 131)
    assert classify_who_variant("ethA_LoF", _LOCI)["lof"] == "ethA"


def test_stop_and_lof_match_a_frameshift_not_an_ambiguous_codon():
    stop = classify_who_variant("ethA_p.Cys131Ter", _LOCI)
    lof = classify_who_variant("ethA_LoF", _LOCI)
    assert call_matches_classified("ethA", "391_del_c", "frameshift", 131, stop)
    assert call_matches_classified("ethA", "391_del_c", "frameshift", 131, lof)
    assert not call_matches_classified("ethA", "C131X", "other", 131, stop)
    assert not call_matches_classified("ethA", "C131W", "missense", 131, stop)
    assert call_matches_classified("fabG1", "c-15t", "promoter", None, {"token": ("fabG1", "c-15t"), "ter_codon": None, "lof": None, "start": None})
