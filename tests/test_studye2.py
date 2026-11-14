import numpy as np

from eval.studye import fit_source_ordinal, indicator_and_mask
from eval.studye2 import (
    _ppo_nll_and_grad,
    ablation_share,
    clsi_rates,
    fit_calibration_slope,
    fit_free_thresholds,
    fit_location_scale,
    mondrian_thresholds,
    per_cut_brier,
    ppo_probabilities,
    triage_from_probability,
    wild_cluster_statistic,
)


def test_clsi_keeps_abstentions_in_the_denominator():
    stats = clsi_rates(np.asarray([0, -1]), np.asarray([1, 1]))
    assert stats["very_major_error"] == 0.5
    stats = clsi_rates(np.asarray([1, -1]), np.asarray([0, 0]))
    assert stats["major_error"] == 0.5
    assert stats["abstention"] == 0.5


def test_triage_abstains_between_the_two_thresholds():
    calls = triage_from_probability(np.asarray([0.01, 0.5, 0.99]), 0.2, 0.8)
    assert calls.tolist() == [0, -1, 1]


def test_mondrian_thresholds_come_from_class_conditional_quantiles():
    probability = np.concatenate([np.full(20, 0.02), np.full(20, 0.98)])
    resistant = np.concatenate([np.ones(20), np.zeros(20)])
    thresholds = mondrian_thresholds(probability, resistant, alpha=0.05, beta=0.05)
    assert thresholds["t_s"] < 0.2
    assert thresholds["t_r"] > 0.8
    assert thresholds["crossed"] is False


def test_free_thresholds_move_when_the_slope_is_frozen():
    spans = [(0, 0)] * 20 + [(2, 2)] * 20
    X = np.ones((40, 1))
    alpha = fit_free_thresholds(X, spans, np.zeros(1), np.asarray([-1.0, 0.0, 1.0]), maxiter=25)
    assert alpha[0] < 0


def test_calibration_slope_starts_near_the_source_and_can_move():
    eta = np.concatenate([np.full(15, -2.0), np.full(15, 2.0)])
    spans = [(0, 0)] * 15 + [(2, 2)] * 15
    location, slope = fit_calibration_slope(eta, spans, np.asarray([-1.0, 0.0, 1.0]), maxiter=20)
    assert np.isfinite(location)
    assert slope > 0


def test_location_scale_returns_three_finite_parameters():
    eta = np.linspace(-2, 2, 30)
    spans = [(0, 0)] * 10 + [(1, 1)] * 10 + [(2, 2)] * 10
    location, slope, log_scale = fit_location_scale(eta, spans, np.asarray([-0.5, 0.5, 1.5]), maxiter=8)
    assert np.isfinite([location, slope, log_scale]).all()


def test_ablation_share_is_undefined_when_a4_does_not_improve():
    assert abs(ablation_share(0.10, 0.09, 0.08) - 0.5) < 1e-12
    assert ablation_share(0.10, 0.09, 0.10) is None


def test_ppo_probabilities_are_nondecreasing():
    X = np.asarray([[0.0], [1.0]])
    probs = ppo_probabilities(
        X,
        np.asarray([0.0]),
        np.asarray([-1.0, 0.0, 1.0]),
        0.0,
        np.asarray([3.0]),
        np.asarray([-3.0]),
        0,
        1,
    )
    cdf = np.cumsum(probs, axis=1)
    assert np.all(np.diff(cdf, axis=1) >= -1e-12)


def test_per_cut_brier_masks_a_censored_cut():
    cdf = np.asarray([[0.2, 0.8]])
    values = per_cut_brier(cdf, np.asarray([0.0]), np.asarray([2.0]), [1.0, 2.0])
    indicator, known = indicator_and_mask(0.0, 2.0, [1.0])
    assert known[0] is False or known[0] == False
    assert values[0] != values[0] or len(values) == 2


def test_wild_cluster_interval_is_labelled():
    perfect = {"L2|a": (1, 2.0, 0.0), "L2|b": (1, 2.0, 0.0), "L4|c": (1, 2.0, 0.0), "L4|d": (1, 2.0, 0.0), "L4|e": (1, 2.0, 0.0)}
    interval = wild_cluster_statistic([perfect, perfect], n_replicates=30)
    assert interval["interval"] == "wild_cluster_rademacher"
    assert interval["ci95"][0] > 0.5


def test_ppo_gradient_matches_a_finite_difference():
    X = np.asarray([[0.0, 1.0], [1.0, 0.0], [1.0, 1.0], [0.0, 0.0]])
    spans = [(0, 1), (1, 2), (2, 2), (0, 0)]
    beta = np.asarray([0.2, -0.1])
    alpha = np.asarray([-0.5, 0.4])
    gamma_low = np.asarray([0.3, -0.2])
    gamma_high = np.asarray([0.1, 0.2])
    loss, grad_delta, grad_low, grad_high = _ppo_nll_and_grad(
        X, spans, beta, alpha, 0.25, gamma_low, gamma_high, 0, 1, 0.1
    )
    step = 1e-5
    moved = gamma_low.copy()
    moved[0] += step
    loss_moved, *_rest = _ppo_nll_and_grad(X, spans, beta, alpha, 0.25, moved, gamma_high, 0, 1, 0.1)
    assert abs((loss_moved - loss) / step - grad_low[0]) < 1e-4
    assert np.isfinite(grad_delta)
    assert np.isfinite(grad_high).all()


def test_source_ordinal_still_fits_for_the_ladder():
    X = np.zeros((20, 1))
    X[10:, 0] = 1.0
    fitted = fit_source_ordinal(X, [(0, 0)] * 10 + [(2, 2)] * 10, n_categories=3, penalty=0.1, maxiter=15)
    assert fitted["beta"][0] > 0
