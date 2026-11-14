"""Study E ordinal MIC helpers. No sealed path and no per-isolate output."""

from __future__ import annotations

import numpy as np
from scipy.optimize import minimize
from scipy.special import expit
from scipy.stats import norm

from eval.metrics import brier

LAMBDAS = (0.01, 0.1, 1.0, 10.0, 100.0)


def finite_concentrations(wells: list[str]) -> list[float]:
    values = []
    for well in wells:
        text = str(well).strip()
        if text[:1] in "<>" or text[:2] in {"<=", ">="}:
            continue
        values.append(float(text))
    return sorted(set(values))


def category_table(points: list[float]) -> dict:
    """Point wells plus a left tail and a right tail."""
    if len(points) < 2:
        raise ValueError("An ordinal grid needs at least two finite wells.")
    cuts = [float(value) for value in points]
    names = ["below"] + [str(value) for value in cuts] + ["above"]
    return {"cuts": cuts, "names": names, "n_categories": len(names)}


def _overlaps(low: float, high: float, left: float, right: float) -> bool:
    return low <= right and high >= left


def observation_span(low: float, high: float, cuts: list[float]) -> tuple[int, int] | None:
    """Inclusive category span covered by a MIC interval. None if it misses the grid."""
    n_points = len(cuts)
    spans = []
    # Category 0 is everything strictly below the first point well.
    if _overlaps(low, high, float("-inf"), np.nextafter(cuts[0], float("-inf"))):
        spans.append(0)
    for index, point in enumerate(cuts):
        if _overlaps(low, high, point, point):
            spans.append(index + 1)
    if _overlaps(low, high, np.nextafter(cuts[-1], float("inf")), float("inf")):
        spans.append(n_points + 1)
    if not spans:
        return None
    return min(spans), max(spans)


def indicator_and_mask(low: float, high: float, cuts: list[float]) -> tuple[np.ndarray, np.ndarray]:
    """I(MIC <= c) where the interval determines it, and a mask of those cutpoints."""
    known = np.zeros(len(cuts), dtype=bool)
    indicator = np.zeros(len(cuts), dtype=float)
    for index, cut in enumerate(cuts):
        if high <= cut:
            known[index] = True
            indicator[index] = 1.0
        elif low > cut:
            known[index] = True
            indicator[index] = 0.0
    return indicator, known


def ranked_probability_rows(cdf: np.ndarray, low: np.ndarray, high: np.ndarray, cuts: list[float]) -> np.ndarray:
    """Per-row masked RPS. A row with no unmasked cutpoint is NaN."""
    cdf = np.asarray(cdf, dtype=float)
    scores = np.empty(cdf.shape[0], dtype=float)
    for row in range(cdf.shape[0]):
        indicator, known = indicator_and_mask(float(low[row]), float(high[row]), cuts)
        if not np.any(known):
            scores[row] = np.nan
            continue
        residual = cdf[row, known] - indicator[known]
        scores[row] = float(np.mean(residual**2))
    return scores


def mean_rps(cdf: np.ndarray, low: np.ndarray, high: np.ndarray, cuts: list[float]) -> float:
    scores = ranked_probability_rows(cdf, low, high, cuts)
    finite = scores[np.isfinite(scores)]
    if len(finite) == 0:
        return float("nan")
    return float(np.mean(finite))


def _alphas(alpha0: float, raw: np.ndarray) -> np.ndarray:
    if len(raw) == 0:
        return np.asarray([alpha0], dtype=float)
    increments = np.logaddexp(0.0, raw)
    return np.concatenate([np.asarray([alpha0]), alpha0 + np.cumsum(increments)])


def _probabilities(eta: np.ndarray, alpha: np.ndarray) -> np.ndarray:
    n = len(eta)
    k = len(alpha) + 1
    cdf = np.empty((n, len(alpha)), dtype=float)
    for index, threshold in enumerate(alpha):
        cdf[:, index] = expit(threshold - eta)
    probs = np.empty((n, k), dtype=float)
    probs[:, 0] = cdf[:, 0]
    for index in range(1, len(alpha)):
        probs[:, index] = np.clip(cdf[:, index] - cdf[:, index - 1], 0.0, None)
    probs[:, -1] = np.clip(1.0 - cdf[:, -1], 0.0, None)
    return probs


def cdf_at_cuts(probs: np.ndarray, cuts: list[float]) -> np.ndarray:
    """P(MIC <= cut). The left tail is below the first cut. The right tail is above the last."""
    # probs columns: left tail, one per cut, right tail.
    out = np.empty((probs.shape[0], len(cuts)), dtype=float)
    # Column 0 is the left tail. Columns 1..len(cuts) are the point wells.
    for index in range(len(cuts)):
        out[:, index] = np.sum(probs[:, : index + 2], axis=1)
    return out


def median_category(probs: np.ndarray) -> np.ndarray:
    cumulative = np.cumsum(probs, axis=1)
    return np.argmax(cumulative >= 0.5, axis=1).astype(int)


def _grouped_spans(spans: list[tuple[int, int]]) -> dict[tuple[int, int], np.ndarray]:
    groups: dict[tuple[int, int], list[int]] = {}
    for index, span in enumerate(spans):
        groups.setdefault(span, []).append(index)
    return {key: np.asarray(value, dtype=int) for key, value in groups.items()}


def ordinal_nll_and_grad(
    beta: np.ndarray,
    delta: float,
    alpha: np.ndarray,
    X: np.ndarray,
    spans: list[tuple[int, int]],
    *,
    penalty: float,
    anchor: np.ndarray | None,
    lam: float,
) -> tuple[float, np.ndarray, float]:
    """Mean censored NLL. Returns the loss, d(loss)/d beta, and d(loss)/d delta."""
    eta = delta + X @ beta
    groups = _grouped_spans(spans)
    n = len(eta)
    d_eta = np.zeros(n, dtype=float)
    d_alpha = np.zeros(len(alpha), dtype=float)
    total = 0.0
    for (lo, hi), rows in groups.items():
        eta_rows = eta[rows]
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
        total += float(-np.sum(np.log(mass)))
        scale = -1.0 / mass
        d_eta[rows] = scale * (-d_high - (-d_low))
        if hi < len(alpha):
            np.add.at(d_alpha, hi, np.sum(scale * d_high))
        if lo > 0:
            np.add.at(d_alpha, lo - 1, np.sum(scale * (-d_low)))
    loss = total / n
    d_eta /= n
    d_alpha /= n
    grad = X.T @ d_eta
    if anchor is None:
        loss += 0.5 * penalty * float(np.dot(beta, beta))
        grad = grad + penalty * beta
    else:
        gap = beta - anchor
        loss += 0.5 * lam * float(np.dot(gap, gap))
        grad = grad + lam * gap
    return loss, grad, float(np.sum(d_eta)), d_alpha


def _pack_alpha(point: np.ndarray, width: int, n_alpha: int) -> tuple[np.ndarray, float, np.ndarray]:
    beta = point[:width]
    alpha0 = float(point[width])
    raw = point[width + 1 :]
    return beta, alpha0, _alphas(alpha0, raw)


def fit_source_ordinal(
    X: np.ndarray,
    spans: list[tuple[int, int]],
    n_categories: int,
    *,
    penalty: float = 1.0,
    maxiter: int = 40,
) -> dict:
    width = X.shape[1]
    n_alpha = n_categories - 1
    start = np.zeros(width + n_alpha)
    start[width] = -1.0
    if n_alpha > 1:
        start[width + 1 :] = 0.0

    def objective(point: np.ndarray) -> tuple[float, np.ndarray]:
        beta, alpha0, alpha = _pack_alpha(point, width, n_alpha)
        loss, grad_beta, _grad_delta, grad_alpha = ordinal_nll_and_grad(
            beta, 0.0, alpha, X, spans, penalty=penalty, anchor=None, lam=0.0
        )
        grad = np.zeros_like(point)
        grad[:width] = grad_beta
        # Backpropagate ordered thresholds. alpha[j] = alpha0 + sum_{t=1..j} softplus(raw[t]).
        raw = point[width + 1 :]
        grad[width] = float(np.sum(grad_alpha))
        if len(raw):
            softplus_grad = expit(raw)
            tail = np.cumsum(grad_alpha[::-1])[::-1]
            grad[width + 1 :] = tail[1:] * softplus_grad
        return loss, grad

    result = minimize(objective, start, method="L-BFGS-B", jac=True, options={"maxiter": maxiter})
    beta, alpha0, alpha = _pack_alpha(result.x, width, n_alpha)
    return {"beta": beta, "alpha": alpha, "success": bool(result.success), "nit": int(result.nit)}


def fit_shift(
    X: np.ndarray,
    spans: list[tuple[int, int]],
    beta: np.ndarray,
    alpha: np.ndarray,
) -> float:
    def objective(point: np.ndarray) -> tuple[float, np.ndarray]:
        loss, _grad_beta, grad_delta, _grad_alpha = ordinal_nll_and_grad(
            beta, float(point[0]), alpha, X, spans, penalty=0.0, anchor=beta, lam=0.0
        )
        return loss, np.asarray([grad_delta])

    result = minimize(objective, np.zeros(1), method="L-BFGS-B", jac=True, options={"maxiter": 30})
    return float(result.x[0])


def predict_probs(X: np.ndarray, beta: np.ndarray, alpha: np.ndarray, delta: float = 0.0) -> np.ndarray:
    return _probabilities(delta + X @ beta, alpha)


def fit_l2sp(
    X: np.ndarray,
    spans: list[tuple[int, int]],
    beta_src: np.ndarray,
    alpha: np.ndarray,
    lam: float,
    *,
    maxiter: int = 25,
) -> tuple[np.ndarray, float]:
    width = X.shape[1]
    start = np.concatenate([beta_src, np.zeros(1)])

    def objective(point: np.ndarray) -> tuple[float, np.ndarray]:
        beta = point[:width]
        delta = float(point[-1])
        loss, grad_beta, grad_delta, _grad_alpha = ordinal_nll_and_grad(
            beta, delta, alpha, X, spans, penalty=0.0, anchor=beta_src, lam=lam
        )
        grad = np.concatenate([grad_beta, np.asarray([grad_delta])])
        return loss, grad

    result = minimize(objective, start, method="L-BFGS-B", jac=True, options={"maxiter": maxiter})
    return result.x[:width], float(result.x[-1])


def choose_lambda(
    X: np.ndarray,
    spans: list[tuple[int, int]],
    low: np.ndarray,
    high: np.ndarray,
    cuts: list[float],
    beta_src: np.ndarray,
    alpha: np.ndarray,
    folds: list[tuple[np.ndarray, np.ndarray]] | None,
) -> tuple[float, str]:
    if not folds:
        return 10.0, "fallback_lambda_10_no_folds"
    scored = []
    for lam in LAMBDAS:
        losses = []
        for train, test in folds:
            if len(train) < 2 or len(test) < 1:
                continue
            beta, delta = fit_l2sp(X[train], [spans[int(i)] for i in train], beta_src, alpha, lam)
            cdf = cdf_at_cuts(predict_probs(X[test], beta, alpha, delta), cuts)
            losses.append(mean_rps(cdf, low[test], high[test], cuts))
        finite = [value for value in losses if np.isfinite(value)]
        if finite:
            scored.append((float(np.mean(finite)), lam))
    if not scored:
        return 10.0, "fallback_lambda_10_folds_failed"
    scored.sort(key=lambda item: (item[0], item[1]))
    return float(scored[0][1]), "inner_cv"


def essential_agreement(pred: np.ndarray, spans: list[tuple[int, int]]) -> float:
    hits = []
    for guess, (lo, hi) in zip(pred, spans, strict=True):
        hits.append(int(lo) - 1 <= int(guess) <= int(hi) + 1)
    return float(np.mean(hits)) if hits else float("nan")


def ecoff_probability(cdf_row_at_ecoff: np.ndarray) -> np.ndarray:
    """P(MIC > ECOFF) when the ECOFF is one of the cutpoints."""
    return 1.0 - np.asarray(cdf_row_at_ecoff, dtype=float)


def triage_calls(probs: np.ndarray, border_index: int, tau: float) -> np.ndarray:
    """Return 0 for S, 1 for R, and -1 for abstain."""
    below = np.sum(probs[:, :border_index], axis=1)
    border = probs[:, border_index]
    above = np.sum(probs[:, border_index + 1 :], axis=1)
    calls = np.where(above >= below, 1, 0).astype(int)
    calls[border >= tau] = -1
    return calls


def very_major_and_abstention(calls: np.ndarray, resistant: np.ndarray) -> dict:
    """resistant is 1/0 on rows that have an ECOFF call. calls align with those rows."""
    abstention = float(np.mean(calls < 0)) if len(calls) else float("nan")
    called_resistant = (calls >= 0) & (resistant == 1)
    if not np.any(called_resistant):
        vme = float("nan")
    else:
        vme = float(np.mean(calls[called_resistant] == 0))
    return {"very_major_error": vme, "abstention": abstention, "n_called_resistant": int(called_resistant.sum())}


def fit_bcts(probability: np.ndarray, y: np.ndarray) -> tuple[float, float]:
    """Bias-corrected temperature scaling. Returns temperature and bias."""
    logit = np.log(np.clip(probability, 1e-6, 1 - 1e-6) / np.clip(1 - probability, 1e-6, 1 - 1e-6))

    def objective(point: np.ndarray) -> float:
        temperature = float(np.exp(point[0]))
        bias = float(point[1])
        pred = expit(logit / temperature + bias)
        pred = np.clip(pred, 1e-6, 1 - 1e-6)
        return float(-np.mean(y * np.log(pred) + (1 - y) * np.log(1 - pred)))

    result = minimize(objective, np.zeros(2), method="L-BFGS-B")
    return float(np.exp(result.x[0])), float(result.x[1])


def apply_bcts(probability: np.ndarray, temperature: float, bias: float) -> np.ndarray:
    logit = np.log(np.clip(probability, 1e-6, 1 - 1e-6) / np.clip(1 - probability, 1e-6, 1 - 1e-6))
    return expit(logit / temperature + bias)


def mlls_prior(probability: np.ndarray, source_prevalence: float, *, steps: int = 50) -> float:
    """EM prior under label shift. probability is the calibrated source P(Y=1|X)."""
    pi = float(np.clip(source_prevalence, 1e-4, 1 - 1e-4))
    source = float(np.clip(source_prevalence, 1e-4, 1 - 1e-4))
    p = np.clip(probability, 1e-6, 1 - 1e-6)
    for _ in range(steps):
        w1 = pi / source
        w0 = (1.0 - pi) / (1.0 - source)
        responsibility = (w1 * p) / (w1 * p + w0 * (1.0 - p))
        updated = float(np.mean(responsibility))
        if abs(updated - pi) < 1e-8:
            pi = updated
            break
        pi = updated
    return float(np.clip(pi, 1e-4, 1 - 1e-4))


def shifted_binary(probability: np.ndarray, source_prevalence: float, target_prevalence: float) -> np.ndarray:
    p = np.clip(probability, 1e-6, 1 - 1e-6)
    source = float(np.clip(source_prevalence, 1e-4, 1 - 1e-4))
    target = float(np.clip(target_prevalence, 1e-4, 1 - 1e-4))
    w1 = target / source
    w0 = (1.0 - target) / (1.0 - source)
    return (w1 * p) / (w1 * p + w0 * (1.0 - p))


def bbse_prior(confusion: np.ndarray, target_predicted_rate: float) -> tuple[float, str]:
    """Solve C @ pi = mu for a binary confusion matrix. C columns are true classes 0, 1."""
    matrix = np.asarray(confusion, dtype=float)
    if matrix.shape != (2, 2):
        raise ValueError("BBSE expects a 2 by 2 confusion matrix.")
    mu = np.asarray([1.0 - target_predicted_rate, target_predicted_rate], dtype=float)
    condition = float(np.linalg.cond(matrix))
    if not np.isfinite(condition) or condition > 1e6:
        return float("nan"), "singular_confusion"
    pi = np.linalg.solve(matrix, mu)
    pi = np.clip(pi, 0.0, None)
    total = float(pi.sum())
    if total <= 0:
        return float("nan"), "nonpositive_solution"
    return float(pi[1] / total), "solved"


def confusion_from_predictions(y: np.ndarray, predicted: np.ndarray) -> np.ndarray:
    """Columns are true class, rows are predicted class."""
    matrix = np.zeros((2, 2), dtype=float)
    for truth in (0, 1):
        mask = y == truth
        denom = int(mask.sum())
        if denom == 0:
            matrix[:, truth] = 0.5
            continue
        matrix[1, truth] = float(np.mean(predicted[mask] == 1))
        matrix[0, truth] = 1.0 - matrix[1, truth]
    return matrix


def binary_brier(y: np.ndarray, probability: np.ndarray) -> float:
    return float(brier(y, probability))


def gaussian_interval_model(
    X: np.ndarray,
    low: np.ndarray,
    high: np.ndarray,
    *,
    penalty: float = 1.0,
    maxiter: int = 30,
) -> dict:
    """L2 Gaussian on log2 MIC intervals. Returns weights, intercept, and log sigma."""
    finite = np.isfinite(low) | np.isfinite(high)
    X_fit = np.asarray(X, dtype=float)[finite]
    low_fit = np.asarray(low, dtype=float)[finite]
    high_fit = np.asarray(high, dtype=float)[finite]
    width = X_fit.shape[1]
    start = np.zeros(width + 2)

    def nll(point: np.ndarray) -> float:
        weights = point[:-2]
        intercept = point[-2]
        sigma = float(np.exp(point[-1]))
        mu = intercept + X_fit @ weights
        exact = np.isfinite(low_fit) & np.isfinite(high_fit) & (np.abs(high_fit - low_fit) <= 1e-8)
        censored = ~exact
        log_terms = np.empty(len(mu))
        if np.any(exact):
            log_terms[exact] = norm.logpdf(low_fit[exact], loc=mu[exact], scale=sigma)
        if np.any(censored):
            low_c = low_fit[censored]
            high_c = high_fit[censored]
            mu_c = mu[censored]
            z_low = np.full(mu_c.shape, -np.inf)
            z_high = np.full(mu_c.shape, np.inf)
            known_low = np.isfinite(low_c)
            known_high = np.isfinite(high_c)
            z_low[known_low] = (low_c[known_low] - mu_c[known_low]) / sigma
            z_high[known_high] = (high_c[known_high] - mu_c[known_high]) / sigma
            log_terms[censored] = np.log(np.clip(norm.cdf(z_high) - norm.cdf(z_low), 1e-12, 1.0))
        return float(-np.mean(log_terms) + 0.5 * penalty * np.sum(weights**2))

    result = minimize(nll, start, method="L-BFGS-B", options={"maxiter": maxiter})
    return {
        "beta": result.x[:-2],
        "intercept": float(result.x[-2]),
        "sigma": float(np.exp(result.x[-1])),
        "success": bool(result.success),
    }


def gaussian_cdf(X: np.ndarray, model: dict, log_cuts: np.ndarray, shift: float = 0.0) -> np.ndarray:
    mu = shift + model["intercept"] + X @ model["beta"]
    sigma = model["sigma"]
    out = np.empty((len(mu), len(log_cuts)))
    for index, cut in enumerate(log_cuts):
        out[:, index] = norm.cdf((cut - mu) / sigma)
    return out


def fit_gaussian_shift(
    low: np.ndarray,
    high: np.ndarray,
    mu: np.ndarray,
    sigma: float,
) -> float:
    def nll(point: np.ndarray) -> float:
        shifted = mu + float(point[0])
        exact = np.isfinite(low) & np.isfinite(high) & (np.abs(high - low) <= 1e-8)
        censored = ~exact
        log_terms = np.empty(len(mu))
        if np.any(exact):
            log_terms[exact] = norm.logpdf(low[exact], loc=shifted[exact], scale=sigma)
        if np.any(censored):
            low_c = low[censored]
            high_c = high[censored]
            mu_c = shifted[censored]
            z_low = np.full(mu_c.shape, -np.inf)
            z_high = np.full(mu_c.shape, np.inf)
            known_low = np.isfinite(low_c)
            known_high = np.isfinite(high_c)
            z_low[known_low] = (low_c[known_low] - mu_c[known_low]) / sigma
            z_high[known_high] = (high_c[known_high] - mu_c[known_high]) / sigma
            log_terms[censored] = np.log(np.clip(norm.cdf(z_high) - norm.cdf(z_low), 1e-12, 1.0))
        return float(-np.mean(log_terms))

    result = minimize(nll, np.zeros(1), method="L-BFGS-B", options={"maxiter": 20})
    return float(result.x[0])


def _ratio(left: float, right: float) -> float | None:
    if left > 0:
        return (left - right) / left
    return None


def site_cluster_relative(
    per_seed: list[dict[str, tuple[int, float, float]]],
    *,
    seed: int = 20261114,
    n_replicates: int = 2000,
) -> dict:
    """One site resample, applied to every seed, then the seeds are averaged.

    ``per_seed`` maps a site id to ``(n, sum of model-i RPS, sum of arm RPS)``.
    """
    if not per_seed:
        return {"mean": None, "ci95": [None, None], "n": 0, "interval": "empty"}
    universe = sorted(set().union(*(item.keys() for item in per_seed)))
    point = []
    for sites in per_seed:
        n = sum(value[0] for value in sites.values())
        left = sum(value[1] for value in sites.values())
        right = sum(value[2] for value in sites.values())
        ratio = _ratio(left / n, right / n) if n else None
        if ratio is not None:
            point.append(ratio)
    if len(universe) < 5:
        from eval.studyd import bootstrap_intervals

        summary = bootstrap_intervals(point, seed=seed) if point else {"mean": None, "ci95": [None, None], "n": 0}
        summary["interval"] = "seed_bootstrap_fallback"
        summary["n_sites"] = len(universe)
        return summary
    rng = np.random.default_rng(seed)
    draws = []
    for _ in range(n_replicates):
        chosen = rng.choice(universe, size=len(universe), replace=True)
        seed_values = []
        for sites in per_seed:
            n = 0
            left = 0.0
            right = 0.0
            for site in chosen:
                item = sites.get(str(site))
                if item is None:
                    continue
                n += int(item[0])
                left += float(item[1])
                right += float(item[2])
            ratio = _ratio(left / n, right / n) if n else None
            if ratio is not None:
                seed_values.append(ratio)
        if seed_values:
            draws.append(float(np.mean(seed_values)))
    return {
        "mean": float(np.mean(draws)) if draws else None,
        "ci95": [float(np.quantile(draws, 0.025)), float(np.quantile(draws, 0.975))] if draws else [None, None],
        "n": len(per_seed),
        "n_sites": len(universe),
        "interval": "site_cluster_shared_draw",
        "point_mean_of_seed_ratios": float(np.mean(point)) if point else None,
    }


def lineage_cluster_relative(lineage_means: list[float], *, seed: int = 20261114, n_replicates: int = 2000) -> dict:
    """Resample the lineage means with replacement. Descriptive only."""
    values = np.asarray(lineage_means, dtype=float)
    rng = np.random.default_rng(seed)
    draws = rng.choice(values, size=(n_replicates, len(values)), replace=True).mean(axis=1)
    return {
        "mean": float(values.mean()) if len(values) else None,
        "ci95": [float(np.quantile(draws, 0.025)), float(np.quantile(draws, 0.975))] if len(values) else [None, None],
        "n_lineages": int(len(values)),
        "lineage_means": [float(value) for value in values],
        "interval": "lineage_cluster_descriptive",
        "success_test": False,
    }
