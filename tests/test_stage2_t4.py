"""Diagnostics used on the fold_L4 source. No sealed labels."""

from __future__ import annotations

import numpy as np

from pilot.diagnostics import editable_mass, murphy, oracle_path, resistant_gap


def test_resistant_gap_counts_rows_with_no_listed_column():
    X = np.array([[1.0, 0.0], [0.0, 0.0], [0.0, 1.0]])
    y = np.array([1.0, 1.0, 0.0])
    lineage = np.array(["L1", "L1", "L1"])
    gap = resistant_gap(X, y, lineage, np.array([0]))
    assert gap["L1"]["resistant"] == 2
    assert gap["L1"]["without"] == 1
    assert gap["L1"]["fraction_without"] == 0.5


def test_murphy_of_a_perfect_forecast_has_no_reliability():
    y = np.array([0.0, 0.0, 1.0, 1.0])
    probability = np.array([0.0, 0.0, 1.0, 1.0])
    parts = murphy(y, probability)
    assert parts["reliability"] == 0.0
    assert parts["calibration_in_the_large"] == 0.0
    assert abs(parts["brier"] - (parts["reliability"] - parts["resolution"] + parts["uncertainty"])) < 1e-9


def test_oracle_gain_is_never_negative():
    y = np.array([0.0, 0.0, 1.0, 1.0, 0.0, 1.0])
    X = np.column_stack([y, 1.0 - y])
    beta = np.array([4.0, -1.0])
    path = oracle_path(
        X[:4],
        y[:4],
        X[4:],
        y[4:],
        beta,
        ["keep", "drop"],
        set(),
        kappa=0.5,
        max_edits=5,
    )
    assert path["min_delta_brier"] >= -1e-12
    assert path["at_budget"]["5"]["delta_brier"] >= -1e-12


def test_editable_mass_ignores_a_protected_column():
    X = np.ones((2, 2))
    beta = np.array([1.0, -3.0])
    mass = editable_mass(X, beta, np.array([False, True]))
    assert mass["positive"] == 0.0
    assert mass["negative"] == -6.0
