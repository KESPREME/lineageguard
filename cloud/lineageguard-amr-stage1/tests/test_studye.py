import numpy as np

from data_build.mic import parse_mic_interval
from eval.studye import (
    bbse_prior,
    lineage_cluster_relative,
    site_cluster_relative,
    category_table,
    cdf_at_cuts,
    confusion_from_predictions,
    essential_agreement,
    fit_shift,
    fit_source_ordinal,
    indicator_and_mask,
    mean_rps,
    mlls_prior,
    observation_span,
    ordinal_nll_and_grad,
    predict_probs,
    ranked_probability_rows,
    shifted_binary,
    triage_calls,
    very_major_and_abstention,
)


def test_plate_censoring_span_matches_the_emb_wells():
    cuts = [0.12, 0.25, 0.5, 1.0, 2.0, 4.0, 8.0, 16.0, 32.0]
    exact = parse_mic_interval("4.0")
    assert observation_span(*exact, cuts) == (6, 6)
    left = parse_mic_interval("<=0.25")
    assert observation_span(*left, cuts) == (0, 2)
    right = parse_mic_interval(">8")
    assert observation_span(*right, cuts)[0] >= 8
    indicator, known = indicator_and_mask(*parse_mic_interval("<=0.25"), cuts)
    assert known.tolist() == [False, True, True, True, True, True, True, True, True]
    assert indicator[1] == 1.0


def test_perfect_point_forecast_has_zero_rps():
    cuts = [1.0, 2.0, 4.0]
    table = category_table(cuts)
    probs = np.zeros((1, table["n_categories"]))
    probs[0, 2] = 1.0
    cdf = cdf_at_cuts(probs, cuts)
    low, high = parse_mic_interval("2.0")
    assert mean_rps(cdf, np.asarray([low]), np.asarray([high]), cuts) == 0.0


def test_left_censor_masks_the_unknown_cutpoint():
    cuts = [0.12, 0.25, 0.5]
    indicator, known = indicator_and_mask(*parse_mic_interval("<=0.25"), cuts)
    assert not known[0]
    assert known[1] and indicator[1] == 1.0
    cdf = np.asarray([[0.2, 0.4, 0.7]])
    score = ranked_probability_rows(cdf, np.asarray([float("-inf")]), np.asarray([0.25]), cuts)
    # Unmasked cutpoints are 0.25 and 0.5, both with indicator 1.
    expected = float(np.mean([(0.4 - 1.0) ** 2, (0.7 - 1.0) ** 2]))
    assert abs(score[0] - expected) < 1e-12


def test_ordinal_gradient_matches_a_finite_difference():
    rng = np.random.default_rng(0)
    X = rng.normal(size=(12, 3))
    spans = [(0, 0), (1, 1), (2, 3), (1, 2)] * 3
    beta = rng.normal(size=3)
    alpha = np.asarray([-0.5, 0.4, 1.2])
    loss, grad, *_ = ordinal_nll_and_grad(beta, 0.0, alpha, X, spans, penalty=1.0, anchor=None, lam=0.0)
    numerical = np.zeros_like(beta)
    step = 1e-5
    for index in range(len(beta)):
        moved = beta.copy()
        moved[index] += step
        loss_up, *_rest = ordinal_nll_and_grad(moved, 0.0, alpha, X, spans, penalty=1.0, anchor=None, lam=0.0)
        numerical[index] = (loss_up - loss) / step
    assert np.allclose(grad, numerical, atol=1e-4)


def test_shift_moves_toward_higher_mic():
    rng = np.random.default_rng(1)
    X = rng.normal(size=(40, 2))
    beta = np.asarray([0.0, 0.0])
    alpha = np.asarray([-1.0, 0.0, 1.0])
    # High latent values land in the top category. A positive shift raises the latent.
    spans = [(3, 3)] * 40
    delta = fit_shift(X, spans, beta, alpha)
    assert delta > 0


def test_triage_abstains_when_the_border_mass_is_high():
    probs = np.asarray([[0.1, 0.8, 0.1], [0.7, 0.1, 0.2], [0.1, 0.1, 0.8]])
    calls = triage_calls(probs, border_index=1, tau=0.5)
    assert calls.tolist() == [-1, 0, 1]
    stats = very_major_and_abstention(np.asarray([0, -1, 1]), np.asarray([1, 1, 0]))
    assert stats["very_major_error"] == 1.0
    assert abs(stats["abstention"] - 1 / 3) < 1e-12


def test_mlls_and_bbse_recover_a_higher_prior():
    probability = np.full(100, 0.2)
    # Calibrated scores stuck at 0.2 cannot reveal a new prior. Use a two-point mixture.
    probability = np.concatenate([np.full(50, 0.1), np.full(50, 0.9)])
    # Responsibilities under a 0.7 target prior should pull above the source 0.5.
    shifted = shifted_binary(probability, 0.5, 0.7)
    assert float(np.mean(shifted)) > 0.5
    estimated = mlls_prior(probability, 0.5)
    assert 0.3 < estimated < 0.7
    confusion = confusion_from_predictions(np.asarray([0, 0, 1, 1]), np.asarray([0, 0, 1, 1]))
    prior, status = bbse_prior(confusion, 0.75)
    assert status == "solved"
    assert abs(prior - 0.75) < 1e-8


def test_source_ordinal_fit_prefers_the_sign_of_a_feature():
    rng = np.random.default_rng(2)
    X = np.zeros((30, 1))
    X[15:, 0] = 1.0
    spans = [(0, 0)] * 15 + [(2, 2)] * 15
    fitted = fit_source_ordinal(X, spans, n_categories=3, penalty=0.1, maxiter=30)
    assert fitted["beta"][0] > 0
    probs = predict_probs(X, fitted["beta"], fitted["alpha"])
    assert essential_agreement(np.argmax(probs, axis=1), spans) > 0.5


def test_site_cluster_uses_one_shared_draw_and_falls_back_under_five_sites():
    perfect = {str(index): (1, 1.0, 0.0) for index in range(5)}
    interval = site_cluster_relative([perfect, perfect], n_replicates=50)
    assert interval["interval"] == "site_cluster_shared_draw"
    assert interval["ci95"] == [1.0, 1.0]
    short = {str(index): (1, 1.0, 0.5) for index in range(4)}
    fallback = site_cluster_relative([short], n_replicates=20)
    assert fallback["interval"] == "seed_bootstrap_fallback"
    descriptive = lineage_cluster_relative([0.1, 0.2, 0.3], n_replicates=100)
    assert descriptive["success_test"] is False
    assert descriptive["n_lineages"] == 3
