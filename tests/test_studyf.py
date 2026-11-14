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
