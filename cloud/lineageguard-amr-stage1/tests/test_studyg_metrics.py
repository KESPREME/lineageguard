"""Label-free checks for the Study G threshold and partial AUC."""

import numpy as np

from eval.studyg_fit import expected_flags, mcclish_pauc, operating_point


def test_tie_fraction_hits_the_spend():
    scores = np.array([0.1, 0.4, 0.4, 0.4, 0.9])
    tau, fraction = operating_point(scores, 0.4)
    assert abs(expected_flags(scores, tau, fraction) - 0.4 * len(scores)) < 1e-9


def test_mcclish_extremes():
    y = np.array([0, 0, 0, 0, 1, 1, 1, 1])
    perfect = np.array([0.1, 0.2, 0.3, 0.4, 0.6, 0.7, 0.8, 0.9])
    random = np.array([0.1, 0.9, 0.2, 0.8, 0.3, 0.7, 0.4, 0.6])
    assert mcclish_pauc(y, perfect) > 0.9
    assert 0.35 < mcclish_pauc(y, random) < 0.65
