"""Study E2 ordinal fits and the corrected error rates.

The source proportional-odds likelihood stays the Study E interval likelihood.
These helpers add the equal-information ladder. They do not read a target
evaluation row while choosing a penalty.
"""

from __future__ import annotations

import numpy as np
from scipy.optimize import minimize
from scipy.special import expit

from eval.studye import (
    _alphas,
    _grouped_spans,
    _probabilities,
    cdf_at_cuts,
    mean_rps,
    median_category,
    ordinal_nll_and_grad,
    predict_probs,
)

LAMBDAS = (0.01, 0.1, 1.0, 10.0, 100.0)


def weighted_ordinal_nll(
    beta: np.ndarray,
    delta: float,
    alpha: np.ndarray,
    X: np.ndarray,
    spans: list[tuple[int, int]],
    weights: np.ndarray,
    *,
    penalty: float,
    anchor: np.ndarray | None,
    lam: float,
) -> tuple[float, np.ndarray, float, np.ndarray]:
    """Weighted mean censored NLL. Weights are relative, not a probability."""
    eta = delta + X @ beta
    groups = _grouped_spans(spans)
    d_eta = np.zeros(len(eta), dtype=float)
    d_alpha = np.zeros(len(alpha), dtype=float)
    total = 0.0
    weight_total = 0.0
    for (lo, hi), rows in groups.items():
        eta_rows = eta[rows]
        w_rows = weights[rows]
        if hi < len(alpha):
            high = expit(alpha[hi] - eta_rows)
            d_high = high * (1.0 - high)
        else:
            high = np.ones(len(rows))
            d_high = np.zeros(len(rows))
        if lo == 0:
            low = np.zeros(len(rows))
            d_low = np.zeros(len(rows))
        else:
            low = expit(alpha[lo - 1] - eta_rows)
            d_low = low * (1.0 - low)
        mass = np.clip(high - low, 1e-12, None)
        total += float(-np.sum(w_rows * np.log(mass)))
        weight_total += float(np.sum(w_rows))
        scale = -w_rows / mass
        d_eta[rows] = scale * (d_low - d_high)
        if hi < len(alpha):
            np.add.at(d_alpha, hi, np.sum(scale * d_high))
        if lo > 0:
            np.add.at(d_alpha, lo - 1, np.sum(scale * (-d_low)))
    scale_n = weight_total if weight_total > 0 else 1.0
    loss = total / scale_n
    d_eta /= scale_n
    d_alpha /= scale_n
    grad = X.T @ d_eta
    if anchor is None:
        loss += 0.5 * penalty * float(np.dot(beta, beta))
        grad = grad + penalty * beta
    else:
        gap = beta - anchor
        loss += 0.5 * lam * float(np.dot(gap, gap))
        grad = grad + lam * gap
    return loss, grad, float(np.sum(d_eta)), d_alpha


def _alpha_start(alpha: np.ndarray) -> np.ndarray:
    raw = np.zeros(len(alpha), dtype=float)
    raw[0] = float(alpha[0])
    for index in range(1, len(alpha)):
        gap = max(float(alpha[index] - alpha[index - 1]), 1e-6)
        raw[index] = float(np.log(np.expm1(gap))) if gap < 20 else gap
    return raw


def fit_free_thresholds(
    X: np.ndarray,
    spans: list[tuple[int, int]],
    beta: np.ndarray,
    alpha: np.ndarray,
    *,
    maxiter: int = 30,
) -> np.ndarray:
    """A1. Slopes stay frozen. Ordered thresholds are refit."""
    start = _alpha_start(alpha)

    def objective(point: np.ndarray) -> tuple[float, np.ndarray]:
        thresholds = _alphas(float(point[0]), point[1:])
        loss, _grad_beta, _grad_delta, grad_alpha = ordinal_nll_and_grad(
            beta, 0.0, thresholds, X, spans, penalty=0.0, anchor=beta, lam=0.0
        )
        grad = np.zeros_like(point)
        grad[0] = float(np.sum(grad_alpha))
        if len(point) > 1:
            softplus_grad = expit(point[1:])
            tail = np.cumsum(grad_alpha[::-1])[::-1]
            grad[1:] = tail[1:] * softplus_grad
        return loss, grad

    result = minimize(objective, start, method="L-BFGS-B", jac=True, options={"maxiter": maxiter})
    return _alphas(float(result.x[0]), result.x[1:])


def fit_calibration_slope(
    eta: np.ndarray,
    spans: list[tuple[int, int]],
    alpha: np.ndarray,
    *,
    maxiter: int = 30,
) -> tuple[float, float]:
    """A2. a + b * source linear predictor. Starts at the source model."""
    design = np.column_stack([np.ones(len(eta)), eta])

    def objective(point: np.ndarray) -> tuple[float, np.ndarray]:
        loss, grad_beta, _grad_delta, _grad_alpha = ordinal_nll_and_grad(
            point, 0.0, alpha, design, spans, penalty=0.0, anchor=point, lam=0.0
        )
        return loss, grad_beta

    result = minimize(objective, np.asarray([0.0, 1.0]), method="L-BFGS-B", jac=True, options={"maxiter": maxiter})
    return float(result.x[0]), float(result.x[1])


def fit_location_scale(
    eta: np.ndarray,
    spans: list[tuple[int, int]],
    alpha: np.ndarray,
    *,
    maxiter: int = 30,
) -> tuple[float, float, float]:
    """A3. (alpha - a - b * eta) / exp(c). Starts at the source model."""

    def objective(point: np.ndarray) -> tuple[float, np.ndarray]:
        return _location_scale_loss(point, eta, spans, alpha), _location_scale_grad(point, eta, spans, alpha)

    result = minimize(
        objective, np.asarray([0.0, 1.0, 0.0]), method="L-BFGS-B", jac=True, options={"maxiter": maxiter}
    )
    return float(result.x[0]), float(result.x[1]), float(result.x[2])


def _location_scale_loss(point: np.ndarray, eta: np.ndarray, spans: list[tuple[int, int]], alpha: np.ndarray) -> float:
    location, slope, log_scale = (float(value) for value in point)
    scale = float(np.exp(np.clip(log_scale, -4.0, 4.0)))
    shifted = (location + slope * eta) / scale
    loss, _g1, _g2, _g3 = ordinal_nll_and_grad(
        np.zeros(1), 0.0, alpha / scale, shifted.reshape(-1, 1), spans, penalty=0.0, anchor=np.zeros(1), lam=0.0
    )
    return loss


def _location_scale_grad(point: np.ndarray, eta: np.ndarray, spans: list[tuple[int, int]], alpha: np.ndarray) -> np.ndarray:
    base = _location_scale_loss(point, eta, spans, alpha)
    grad = np.zeros(3)
    for index in range(3):
        step = np.array([1e-5, 1e-5, 1e-4])[index]
        moved = point.copy()
        moved[index] += step
        grad[index] = (_location_scale_loss(moved, eta, spans, alpha) - base) / step
    return grad


def predict_location_scale(eta: np.ndarray, alpha: np.ndarray, location: float, slope: float, log_scale: float) -> np.ndarray:
    scale = float(np.exp(np.clip(log_scale, -4.0, 4.0)))
    shifted = (location + slope * eta) / scale
    return _probabilities(shifted, alpha / scale)


def fit_pooled(
    X: np.ndarray,
    spans: list[tuple[int, int]],
    weights: np.ndarray,
    n_categories: int,
    start_beta: np.ndarray,
    start_alpha: np.ndarray,
    *,
    penalty: float = 1.0,
    maxiter: int = 20,
) -> dict:
    width = X.shape[1]
    raw_alpha = _alpha_start(start_alpha)
    start = np.concatenate([start_beta, raw_alpha])

    def objective(point: np.ndarray) -> tuple[float, np.ndarray]:
        beta = point[:width]
        thresholds = _alphas(float(point[width]), point[width + 1 :])
        loss, grad_beta, _grad_delta, grad_alpha = weighted_ordinal_nll(
            beta, 0.0, thresholds, X, spans, weights, penalty=penalty, anchor=None, lam=0.0
        )
        grad = np.zeros_like(point)
        grad[:width] = grad_beta
        grad[width] = float(np.sum(grad_alpha))
        if len(point) > width + 1:
            softplus_grad = expit(point[width + 1 :])
            tail = np.cumsum(grad_alpha[::-1])[::-1]
            grad[width + 1 :] = tail[1:] * softplus_grad
        return loss, grad

    result = minimize(objective, start, method="L-BFGS-B", jac=True, options={"maxiter": maxiter})
    beta = result.x[:width]
    alpha = _alphas(float(result.x[width]), result.x[width + 1 :])
    return {"beta": beta, "alpha": alpha}


def ecoff_logloss_grad(
    eta: np.ndarray,
    y: np.ndarray,
    labelled: np.ndarray,
    alpha_ecoff: float,
) -> tuple[float, np.ndarray]:
    """Mean log loss of P(MIC > ECOFF) = expit(eta - alpha_ecoff) on labelled rows."""
    if not np.any(labelled):
        return 0.0, np.zeros(len(eta))
    margin = eta[labelled] - alpha_ecoff
    prob = expit(margin)
    truth = y[labelled].astype(float)
    prob = np.clip(prob, 1e-12, 1.0 - 1e-12)
    loss = float(-np.mean(truth * np.log(prob) + (1.0 - truth) * np.log(1.0 - prob)))
    per = np.zeros(len(eta))
    per[labelled] = (prob - truth) / max(int(labelled.sum()), 1)
    return loss, per


def mixture_loss(
    beta: np.ndarray,
    delta: float,
    alpha: np.ndarray,
    X: np.ndarray,
    spans: list[tuple[int, int]],
    y: np.ndarray,
    labelled: np.ndarray,
    ecoff_alpha_index: int,
    rho: float,
    *,
    anchor: np.ndarray | None,
    lam: float,
    penalty: float,
) -> tuple[float, np.ndarray, float, np.ndarray]:
    """Interval NLL mixed with the ECOFF log loss. Penalty is applied after the mix."""
    nll, grad_beta, grad_delta, grad_alpha = ordinal_nll_and_grad(
        beta, delta, alpha, X, spans, penalty=0.0, anchor=beta, lam=0.0
    )
    eta = delta + X @ beta
    bce, d_eta = ecoff_logloss_grad(eta, y, labelled, float(alpha[ecoff_alpha_index]))
    loss = (1.0 - rho) * nll + rho * bce
    grad = (1.0 - rho) * grad_beta + rho * (X.T @ d_eta)
    grad_d = (1.0 - rho) * grad_delta + rho * float(np.sum(d_eta))
    # d(mean BCE)/d(alpha_ecoff) = -mean(p - y) = -sum(d_eta on labelled rows).
    grad_alpha = (1.0 - rho) * grad_alpha
    if np.any(labelled):
        grad_alpha[ecoff_alpha_index] += rho * float(-np.sum(d_eta[labelled]))
    if anchor is None:
        loss += 0.5 * penalty * float(np.dot(beta, beta))
        grad = grad + penalty * beta
    else:
        gap = beta - anchor
        loss += 0.5 * lam * float(np.dot(gap, gap))
        grad = grad + lam * gap
    return loss, grad, grad_d, grad_alpha


def fit_ecoff_weighted_source(
    X: np.ndarray,
    spans: list[tuple[int, int]],
    y: np.ndarray,
    labelled: np.ndarray,
    ecoff_alpha_index: int,
    n_categories: int,
    rho: float,
    *,
    penalty: float = 1.0,
    maxiter: int = 40,
) -> dict:
    width = X.shape[1]
    n_alpha = n_categories - 1
    start = np.zeros(width + n_alpha)
    start[width] = -1.0

    def objective(point: np.ndarray) -> tuple[float, np.ndarray]:
        beta = point[:width]
        alpha = _alphas(float(point[width]), point[width + 1 :])
        loss, grad_beta, _grad_delta, grad_alpha = mixture_loss(
            beta, 0.0, alpha, X, spans, y, labelled, ecoff_alpha_index, rho, anchor=None, lam=0.0, penalty=penalty
        )
        grad = np.zeros_like(point)
        grad[:width] = grad_beta
        grad[width] = float(np.sum(grad_alpha))
        if n_alpha > 1:
            softplus_grad = expit(point[width + 1 :])
            tail = np.cumsum(grad_alpha[::-1])[::-1]
            grad[width + 1 :] = tail[1:] * softplus_grad
        return loss, grad

    result = minimize(objective, start, method="L-BFGS-B", jac=True, options={"maxiter": maxiter})
    beta = result.x[:width]
    alpha = _alphas(float(result.x[width]), result.x[width + 1 :])
    return {"beta": beta, "alpha": alpha}


def fit_l2sp_weighted(
    X: np.ndarray,
    spans: list[tuple[int, int]],
    y: np.ndarray,
    labelled: np.ndarray,
    ecoff_alpha_index: int,
    beta_src: np.ndarray,
    alpha: np.ndarray,
    lam: float,
    rho: float,
    *,
    maxiter: int = 25,
) -> tuple[np.ndarray, float]:
    width = X.shape[1]
    start = np.concatenate([beta_src, np.zeros(1)])

    def objective(point: np.ndarray) -> tuple[float, np.ndarray]:
        beta = point[:width]
        delta = float(point[-1])
        loss, grad_beta, grad_delta, _grad_alpha = mixture_loss(
            beta, delta, alpha, X, spans, y, labelled, ecoff_alpha_index, rho,
            anchor=beta_src, lam=lam, penalty=0.0,
        )
        return loss, np.concatenate([grad_beta, np.asarray([grad_delta])])

    result = minimize(objective, start, method="L-BFGS-B", jac=True, options={"maxiter": maxiter})
    return result.x[:width], float(result.x[-1])


def adjacent_cut_indices(n_alpha: int, ecoff_index: int) -> tuple[int, int]:
    """Cumulative-threshold indexes for the cut below the ECOFF and the ECOFF cut.

    cdf_at_cuts stores P(MIC <= cut_j) at the threshold alpha[j + 1] when that
    threshold exists. The ECOFF threshold index in alpha is ecoff_index + 1,
    clipped to the last threshold. The adjacent lower threshold is one below it.
    """
    upper = min(ecoff_index + 1, n_alpha - 1)
    lower = max(upper - 1, 0)
    return lower, upper


def ppo_probabilities(
    X: np.ndarray,
    beta: np.ndarray,
    alpha: np.ndarray,
    delta: float,
    gamma_low: np.ndarray,
    gamma_high: np.ndarray,
    lower_index: int,
    upper_index: int,
) -> np.ndarray:
    base = delta + X @ beta
    extra_low = X @ gamma_low
    extra_high = X @ gamma_high
    cdf = np.empty((len(base), len(alpha)), dtype=float)
    for index in range(len(alpha)):
        eta = base.copy()
        if index >= lower_index:
            eta = eta + extra_low
        if index >= upper_index:
            eta = eta + extra_high
        cdf[:, index] = expit(alpha[index] - eta)
    cdf = np.maximum.accumulate(np.clip(cdf, 0.0, 1.0), axis=1)
    probs = np.empty((len(base), len(alpha) + 1), dtype=float)
    probs[:, 0] = cdf[:, 0]
    for index in range(1, len(alpha)):
        probs[:, index] = cdf[:, index] - cdf[:, index - 1]
    probs[:, -1] = 1.0 - cdf[:, -1]
    return probs


def _ppo_nll_and_grad(
    X: np.ndarray,
    spans: list[tuple[int, int]],
    beta: np.ndarray,
    alpha: np.ndarray,
    delta: float,
    gamma_low: np.ndarray,
    gamma_high: np.ndarray,
    lower_index: int,
    upper_index: int,
    lam: float,
) -> tuple[float, float, np.ndarray, np.ndarray]:
    """Unprojected interval NLL. Scoring applies the monotone projection separately."""
    base = delta + X @ beta
    extra_low = X @ gamma_low
    extra_high = X @ gamma_high
    groups = _grouped_spans(spans)
    n = len(base)
    d_delta = 0.0
    d_low = np.zeros(n)
    d_high = np.zeros(n)
    total = 0.0
    for (lo, hi), rows in groups.items():
        def eta_at(threshold: int) -> np.ndarray:
            eta = base[rows]
            if threshold >= lower_index:
                eta = eta + extra_low[rows]
            if threshold >= upper_index:
                eta = eta + extra_high[rows]
            return eta

        if hi < len(alpha):
            eta_hi = eta_at(hi)
            high = expit(alpha[hi] - eta_hi)
            d_mass_d_eta_hi = -(high * (1.0 - high))
        else:
            high = np.ones(len(rows))
            d_mass_d_eta_hi = np.zeros(len(rows))
            eta_hi = None
        if lo == 0:
            low = np.zeros(len(rows))
            d_mass_d_eta_lo = np.zeros(len(rows))
            eta_lo_index = None
        else:
            eta_lo_index = lo - 1
            eta_lo = eta_at(eta_lo_index)
            low = expit(alpha[eta_lo_index] - eta_lo)
            d_mass_d_eta_lo = low * (1.0 - low)
        mass = np.clip(high - low, 1e-12, None)
        total += float(-np.sum(np.log(mass)))
        scale = -1.0 / mass
        if hi < len(alpha):
            contrib = scale * d_mass_d_eta_hi
            d_delta += float(np.sum(contrib))
            d_low[rows] += contrib * (hi >= lower_index)
            d_high[rows] += contrib * (hi >= upper_index)
        if eta_lo_index is not None:
            contrib = scale * d_mass_d_eta_lo
            d_delta += float(np.sum(contrib))
            d_low[rows] += contrib * (eta_lo_index >= lower_index)
            d_high[rows] += contrib * (eta_lo_index >= upper_index)
    scale_n = float(n if n else 1)
    loss = total / scale_n + 0.5 * lam * (
        float(np.dot(gamma_low, gamma_low)) + float(np.dot(gamma_high, gamma_high))
    )
    grad_low = X.T @ (d_low / scale_n) + lam * gamma_low
    grad_high = X.T @ (d_high / scale_n) + lam * gamma_high
    return loss, d_delta / scale_n, grad_low, grad_high


def fit_ppo(
    X: np.ndarray,
    spans: list[tuple[int, int]],
    beta: np.ndarray,
    alpha: np.ndarray,
    lam: float,
    lower_index: int,
    upper_index: int,
    *,
    maxiter: int = 25,
) -> tuple[float, np.ndarray, np.ndarray]:
    """Penalised non-parallel slopes at two cumulative thresholds. Beta stays frozen."""
    width = X.shape[1]
    start = np.zeros(1 + 2 * width)

    def objective(point: np.ndarray) -> tuple[float, np.ndarray]:
        delta = float(point[0])
        gamma_low = point[1 : 1 + width]
        gamma_high = point[1 + width :]
        loss, grad_delta, grad_low, grad_high = _ppo_nll_and_grad(
            X, spans, beta, alpha, delta, gamma_low, gamma_high, lower_index, upper_index, lam
        )
        return loss, np.concatenate([np.asarray([grad_delta]), grad_low, grad_high])

    result = minimize(objective, start, method="L-BFGS-B", jac=True, options={"maxiter": maxiter})
    return float(result.x[0]), result.x[1 : 1 + width], result.x[1 + width :]


def fit_binary_l2sp(
    X: np.ndarray,
    y: np.ndarray,
    beta_src: np.ndarray,
    lam: float,
    *,
    maxiter: int = 40,
) -> tuple[np.ndarray, float]:
    start = np.concatenate([beta_src, np.zeros(1)])

    def objective(point: np.ndarray) -> tuple[float, np.ndarray]:
        beta = point[:-1]
        intercept = float(point[-1])
        prob = np.clip(expit(intercept + X @ beta), 1e-12, 1.0 - 1e-12)
        loss = float(-np.mean(y * np.log(prob) + (1.0 - y) * np.log(1.0 - prob)))
        gap = beta - beta_src
        loss += 0.5 * lam * float(np.dot(gap, gap))
        d_eta = (prob - y) / len(y)
        grad_beta = X.T @ d_eta + lam * gap
        return loss, np.concatenate([grad_beta, np.asarray([float(np.sum(d_eta))])])

    result = minimize(objective, start, method="L-BFGS-B", jac=True, options={"maxiter": maxiter})
    return result.x[:-1], float(result.x[-1])


def choose_binary_lambda(X, y, beta_src, folds) -> tuple[float, str]:
    if not folds:
        return 10.0, "fallback_lambda_10_no_folds"
    from eval.metrics import brier

    scored = []
    for lam in LAMBDAS:
        losses = []
        for train, test in folds:
            if len(train) < 2 or len(np.unique(y[train])) < 2 or len(test) < 1:
                continue
            beta, intercept = fit_binary_l2sp(X[train], y[train], beta_src, lam, maxiter=20)
            prob = expit(intercept + X[test] @ beta)
            losses.append(float(brier(y[test], prob)))
        if losses:
            scored.append((float(np.mean(losses)), lam))
    if not scored:
        return 10.0, "fallback_lambda_10_folds_failed"
    scored.sort()
    return float(scored[0][1]), "inner_cv"


def clsi_rates(calls: np.ndarray, resistant: np.ndarray) -> dict:
    """VME and ME use every labelled isolate. Abstention stays in the denominator."""
    calls = np.asarray(calls)
    resistant = np.asarray(resistant).astype(int)
    resistant_rows = resistant == 1
    susceptible_rows = resistant == 0
    vme = float(np.mean(calls[resistant_rows] == 0)) if np.any(resistant_rows) else float("nan")
    me = float(np.mean(calls[susceptible_rows] == 1)) if np.any(susceptible_rows) else float("nan")
    abstention = float(np.mean(calls < 0)) if len(calls) else float("nan")
    return {
        "very_major_error": vme,
        "major_error": me,
        "abstention": abstention,
        "n_resistant": int(resistant_rows.sum()),
        "n_susceptible": int(susceptible_rows.sum()),
    }


def triage_from_probability(probability: np.ndarray, t_s: float, t_r: float) -> np.ndarray:
    """0 susceptible, 1 resistant, -1 abstain. A point that meets both cuts is resistant."""
    probability = np.asarray(probability, dtype=float)
    calls = np.full(len(probability), -1, dtype=int)
    calls[probability >= t_r] = 1
    calls[(probability <= t_s) & (probability < t_r)] = 0
    return calls


def mondrian_thresholds(probability: np.ndarray, resistant: np.ndarray, *, alpha: float = 0.05, beta: float = 0.05) -> dict:
    probability = np.asarray(probability, dtype=float)
    resistant = np.asarray(resistant).astype(int)
    resistant_p = probability[resistant == 1]
    susceptible_p = probability[resistant == 0]
    t_s = float(np.quantile(resistant_p, alpha)) if len(resistant_p) else 0.0
    t_r = float(np.quantile(susceptible_p, 1.0 - beta)) if len(susceptible_p) else 1.0
    crossed = bool(t_s >= t_r)
    if crossed:
        t_r = t_s
    return {"t_s": t_s, "t_r": t_r, "crossed": crossed, "n_resistant": int(len(resistant_p)), "n_susceptible": int(len(susceptible_p))}


def ablation_share(rps_a0: float, rps_arm: float, rps_a4: float) -> float | None:
    gain = rps_a0 - rps_a4
    if not np.isfinite(gain) or gain <= 0:
        return None
    return float((rps_a0 - rps_arm) / gain)


def per_cut_brier(cdf: np.ndarray, low: np.ndarray, high: np.ndarray, cuts: list[float]) -> list[float]:
    from eval.studye import indicator_and_mask

    out = []
    for index, cut in enumerate(cuts):
        terms = []
        for row in range(cdf.shape[0]):
            indicator, known = indicator_and_mask(float(low[row]), float(high[row]), [cut])
            if known[0]:
                terms.append(float((cdf[row, index] - indicator[0]) ** 2))
        out.append(float(np.mean(terms)) if terms else float("nan"))
    return out


def _lineage_ratio(site_maps: list[dict[str, tuple[int, float, float]]], weights: dict[str, float] | None) -> float | None:
    """Equal mean of lineage ratios. A site key is 'lineage|site'."""
    lineages: dict[str, list[tuple[str, int, float, float]]] = {}
    for site, payload in site_maps_combined(site_maps).items():
        lineage, _site = site.split("|", 1)
        lineages.setdefault(lineage, []).append((site, *payload))
    ratios = []
    for rows in lineages.values():
        base = np.asarray([row[2] for row in rows], dtype=float)
        cand = np.asarray([row[3] for row in rows], dtype=float)
        if weights is None:
            weights_row = np.ones(len(rows))
        else:
            weights_row = np.asarray([weights[row[0]] for row in rows], dtype=float)
        base_star = base.mean() + weights_row * (base - base.mean())
        cand_star = cand.mean() + weights_row * (cand - cand.mean())
        if float(np.sum(base_star)) <= 0:
            return None
        ratios.append(float(np.sum(base_star - cand_star) / np.sum(base_star)))
    if not ratios:
        return None
    return float(np.mean(ratios))


def site_maps_combined(site_maps: list[dict[str, tuple[int, float, float]]]) -> dict[str, tuple[int, float, float]]:
    """Sum seed-level maps. Used only when one map is passed per call."""
    if len(site_maps) != 1:
        raise ValueError("Pass one seed map.")
    return site_maps[0]


def wild_cluster_statistic(
    per_seed: list[dict[str, tuple[int, float, float]]],
    *,
    seed: int = 20261114,
    n_replicates: int = 2000,
    kind: str = "ratio",
) -> dict:
    """Wild cluster interval of the equal-lineage statistic.

    ``kind='ratio'`` is (baseline - candidate) / baseline.
    ``kind='difference'`` is candidate - baseline, used for Brier non-inferiority.
    """
    if not per_seed:
        return {"mean": None, "ci95": [None, None], "n_sites": 0, "interval": "empty"}
    universe = sorted(set().union(*(item.keys() for item in per_seed)))
    point = []
    for sites in per_seed:
        value = _seed_statistic(sites, None, kind)
        if value is not None:
            point.append(value)
    if len(universe) < 5:
        from eval.studyd import bootstrap_intervals

        summary = bootstrap_intervals(point, seed=seed) if point else {"mean": None, "ci95": [None, None], "n": 0}
        summary["interval"] = "seed_bootstrap_fallback"
        summary["n_sites"] = len(universe)
        summary["passes_wild_rule"] = False
        return summary
    rng = np.random.default_rng(seed)
    draws = []
    for _ in range(n_replicates):
        draw = rng.choice(np.asarray([-1.0, 1.0]), size=len(universe))
        weights = {site: float(draw[index]) for index, site in enumerate(universe)}
        seed_values = []
        for sites in per_seed:
            value = _seed_statistic(sites, weights, kind)
            if value is not None:
                seed_values.append(value)
        if seed_values:
            draws.append(float(np.mean(seed_values)))
    array = np.asarray(draws, dtype=float)
    return {
        "mean": float(np.mean(array)) if len(array) else None,
        "ci95": [float(np.quantile(array, 0.025)), float(np.quantile(array, 0.975))] if len(array) else [None, None],
        "n": len(per_seed),
        "n_sites": len(universe),
        "interval": "wild_cluster_rademacher",
        "point_mean": float(np.mean(point)) if point else None,
    }


def _seed_statistic(sites: dict[str, tuple[int, float, float]], weights: dict[str, float] | None, kind: str) -> float | None:
    lineages: dict[str, list[tuple[str, float, float, float]]] = {}
    for site, (count, base, cand) in sites.items():
        lineage = site.split("|", 1)[0]
        lineages.setdefault(lineage, []).append((site, float(count), float(base), float(cand)))
    values = []
    for rows in lineages.values():
        count = np.asarray([row[1] for row in rows], dtype=float)
        base = np.asarray([row[2] for row in rows], dtype=float)
        cand = np.asarray([row[3] for row in rows], dtype=float)
        if weights is None:
            weights_row = np.ones(len(rows))
        else:
            weights_row = np.asarray([weights.get(row[0], 1.0) for row in rows], dtype=float)

        def recenter(series: np.ndarray) -> np.ndarray:
            return series.mean() + weights_row * (series - series.mean())

        base_star = recenter(base)
        cand_star = recenter(cand)
        if kind == "ratio":
            if float(np.sum(base_star)) <= 0:
                return None
            values.append(float(np.sum(base_star - cand_star) / np.sum(base_star)))
        else:
            count_star = recenter(count)
            if float(np.sum(count_star)) <= 0:
                return None
            values.append(float(np.sum(cand_star - base_star) / np.sum(count_star)))
    if not values:
        return None
    return float(np.mean(values))


def leave_one_site_range(per_seed: list[dict[str, tuple[int, float, float]]], *, kind: str = "ratio") -> dict:
    universe = sorted(set().union(*(item.keys() for item in per_seed))) if per_seed else []
    values = []
    for dropped in universe:
        seed_values = []
        for sites in per_seed:
            kept = {site: payload for site, payload in sites.items() if site != dropped}
            value = _seed_statistic(kept, None, kind)
            if value is not None:
                seed_values.append(value)
        if seed_values:
            values.append(float(np.mean(seed_values)))
    if not values:
        return {"min": None, "max": None, "n_sites": 0}
    return {"min": float(np.min(values)), "max": float(np.max(values)), "n_sites": len(universe)}
