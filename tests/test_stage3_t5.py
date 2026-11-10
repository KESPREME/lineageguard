"""Greedy oracle gain does not exceed an exhaustive search on a toy problem."""

from __future__ import annotations

import numpy as np

from pilot.diagnostics import beam_oracle, oracle_path


def test_greedy_does_not_beat_exhaustive_on_synthetic_data():
    rng = np.random.default_rng(0)
    n = 40
    X = rng.integers(0, 2, size=(n, 3)).astype(float)
    beta = np.array([1.5, -1.2, 0.8])
    y = (X @ beta + rng.normal(0, 0.1, size=n) > 0).astype(float)
    greedy = oracle_path(X[:30], y[:30], X[30:], y[30:], beta, ["A", "B", "C"], set(), kappa=2.0, max_edits=2)
    exhaustive = beam_oracle(
        X[:30], y[:30], X[30:], y[30:], beta, ["A", "B", "C"], set(), kappa=2.0, max_edits=2, beam_width=50
    )
    assert exhaustive["exhaustive"] is True
    assert greedy["at_budget"]["5"]["delta_brier"] <= exhaustive["best_delta"] + 1e-9
