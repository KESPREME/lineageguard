"""Stage 8 exploratory helpers. No sealed path and no per-isolate output."""

from __future__ import annotations

import numpy as np
from scipy.optimize import minimize
from scipy.stats import norm
from sklearn.metrics import average_precision_score, log_loss, roc_auc_score

from eval.metrics import brier
from eval.studyd import choose_candidate, ece, predict_with_intercept
from postprocess.intercept import refit_intercept, sigmoid

LAMBDAS = (0.01, 0.1, 1.0, 10.0, 100.0)
GAMMAS = (0.8, 0.9, 1.1, 1.25)


def log_loss_mean(y: np.ndarray, probability: np.ndarray) -> float:
    probability = np.clip(np.asarray(probability, dtype=float), 1e-6, 1 - 1e-6)
    return float(log_loss(np.asarray(y, dtype=int), probability, labels=[0, 1]))


def ranking(y: np.ndarray, probability: np.ndarray) -> dict:
    y = np.asarray(y, dtype=int)
    probability = np.asarray(probability, dtype=float)
    if len(np.unique(y)) < 2:
        return {"auroc": None, "auprc": None}
    return {
        "auroc": float(roc_auc_score(y, probability)),
        "auprc": float(average_precision_score(y, probability)),
    }


def murphy_decomposition(y: np.ndarray, probability: np.ndarray, *, n_bins: int = 10) -> dict:
    """Ten-bin Murphy partition. Reliability minus resolution plus uncertainty."""
    y = np.asarray(y, dtype=float)
    probability = np.clip(np.asarray(probability, dtype=float), 0.0, 1.0)
    uncertainty = float(np.mean(y) * (1.0 - np.mean(y))) if len(y) else float("nan")
    edges = np.linspace(0.0, 1.0, n_bins + 1)
    reliability = 0.0
    resolution = 0.0
    base = float(np.mean(y)) if len(y) else 0.0
    for index in range(n_bins):
        if index == n_bins - 1:
            mask = (probability >= edges[index]) & (probability <= edges[index + 1])
        else:
            mask = (probability >= edges[index]) & (probability < edges[index + 1])
        if not np.any(mask):
            continue
        weight = float(mask.mean())
        y_bar = float(y[mask].mean())
        p_bar = float(probability[mask].mean())
        reliability += weight * (p_bar - y_bar) ** 2
        resolution += weight * (y_bar - base) ** 2
    total = float(brier(y, probability)) if len(y) else float("nan")
    return {
        "brier": total,
        "reliability": float(reliability),
        "resolution": float(resolution),
        "uncertainty": uncertainty,
        "partition": float(reliability - resolution + uncertainty),
    }


def score_probabilities(y: np.ndarray, probability: np.ndarray) -> dict:
    out = murphy_decomposition(y, probability)
    out.update(ranking(y, probability))
    out["ece"] = ece(y, probability)
    return out


def choose_brier(rows: list[dict]) -> dict:
    anchor = next(row for row in rows if row["name"] == "no_edit")
    legal = [row for row in rows if row["name"] != "no_edit" and row["brier"] < anchor["brier"] - 1e-15]
    if not legal:
        return anchor
    legal.sort(key=lambda row: (row["brier"], row["n_edits"], row["name"]))
    return legal[0]


def choose_logloss(rows: list[dict]) -> dict:
    anchor = next(row for row in rows if row["name"] == "no_edit")
    legal = [row for row in rows if row["name"] != "no_edit" and row["logloss"] < anchor["logloss"] - 1e-15]
    if not legal:
        return anchor
    legal.sort(key=lambda row: (row["logloss"], row["n_edits"], row["name"]))
    return legal[0]


def ece_alone_veto(rows: list[dict]) -> bool:
    """True when some candidate improves Brier and every such candidate worsens ECE."""
    anchor = next(row for row in rows if row["name"] == "no_edit")
    better = [row for row in rows if row["name"] != "no_edit" and row["brier"] < anchor["brier"] - 1e-15]
    if not better:
        return False
    blocked = [row for row in better if row["ece"] > anchor["ece"] + 1e-15]
    return len(blocked) == len(better) and choose_candidate(rows)["name"] == "no_edit"


def prior_adjust(probability: np.ndarray, pi_source: float, pi_target: float) -> np.ndarray:
    probability = np.clip(np.asarray(probability, dtype=float), 1e-6, 1 - 1e-6)
    pi_source = float(np.clip(pi_source, 1e-6, 1 - 1e-6))
    pi_target = float(np.clip(pi_target, 1e-6, 1 - 1e-6))
    odds = probability / (1.0 - probability)
    odds = odds * (pi_target / (1.0 - pi_target)) * ((1.0 - pi_source) / pi_source)
    return odds / (1.0 + odds)


def saerens_em(probability_k: np.ndarray, probability_out: np.ndarray, pi_source: float, *, rounds: int = 50) -> np.ndarray:
    """EM prior fit on the k-set scores. The output rows are adjusted with that prior."""
    pi = float(np.clip(np.mean(probability_k), 1e-3, 1 - 1e-3))
    for _ in range(rounds):
        adjusted = prior_adjust(probability_k, pi_source, pi)
        updated = float(np.clip(np.mean(adjusted), 1e-3, 1 - 1e-3))
        if abs(updated - pi) < 1e-6:
            pi = updated
            break
        pi = updated
    return prior_adjust(probability_out, pi_source, pi)


def beta_strength(prevalences: list[float]) -> tuple[float, str]:
    values = np.asarray(prevalences, dtype=float)
    if len(values) < 2 or float(np.var(values)) <= 1e-12:
        return 10.0, "fallback_m10_source_variance_undefined"
    mean = float(np.mean(values))
    variance = float(np.var(values, ddof=1)) if len(values) > 1 else 0.0
    if not (0.0 < mean < 1.0) or variance <= 1e-12:
        return 10.0, "fallback_m10_source_variance_undefined"
    strength = mean * (1.0 - mean) / variance - 1.0
    if not np.isfinite(strength) or strength <= 0:
        return 10.0, "fallback_m10_source_variance_undefined"
    return float(strength), "method_of_moments"


def shrunk_prevalence(resistant: int, k: int, pi_source: float, strength: float) -> float:
    return float((resistant + strength * pi_source) / (k + strength))


def shifted_intercept_probability(
    X_source: np.ndarray,
    y_source: np.ndarray,
    X_out: np.ndarray,
    beta: np.ndarray,
    pi_source: float,
    pi_target: float,
) -> np.ndarray:
    intercept = refit_intercept(X_source @ beta, y_source)
    shift = np.log(pi_target / (1.0 - pi_target)) - np.log(pi_source / (1.0 - pi_source))
    return sigmoid(intercept + shift + X_out @ beta)


def _fit_l2sp(X: np.ndarray, y: np.ndarray, beta: np.ndarray, lam: float) -> tuple[np.ndarray, float]:
    y = np.asarray(y, dtype=float)
    beta = np.asarray(beta, dtype=float)
    start = np.concatenate([beta, np.zeros(1)])

    def objective(point: np.ndarray) -> tuple[float, np.ndarray]:
        weights = point[:-1]
        intercept = point[-1]
        probability = np.clip(sigmoid(intercept + X @ weights), 1e-6, 1 - 1e-6)
        loss = -np.mean(y * np.log(probability) + (1.0 - y) * np.log(1.0 - probability))
        penalty = lam * np.sum((weights - beta) ** 2)
        residual = (probability - y) / len(y)
        gradient = np.concatenate([X.T @ residual + 2.0 * lam * (weights - beta), [float(np.sum(residual))]])
        return float(loss + penalty), gradient

    result = minimize(objective, start, method="L-BFGS-B", jac=True)
    return result.x[:-1], float(result.x[-1])


def l2_sp_predict(
    X_k: np.ndarray,
    y_k: np.ndarray,
    X_out: np.ndarray,
    beta: np.ndarray,
    folds: list[tuple[np.ndarray, np.ndarray]],
) -> tuple[np.ndarray, float]:
    scored = []
    for lam in LAMBDAS:
        losses = []
        for train, test in folds:
            if len(np.unique(y_k[train])) < 2:
                probability = np.full(len(test), float(np.mean(y_k[train])))
            else:
                weights, intercept = _fit_l2sp(X_k[train], y_k[train], beta, lam)
                probability = sigmoid(intercept + X_k[test] @ weights)
            losses.append(brier(y_k[test], probability))
        scored.append((float(np.mean(losses)), lam))
    scored.sort(key=lambda item: (item[0], item[1]))
    lam = scored[0][1]
    weights, intercept = _fit_l2sp(X_k, y_k, beta, lam)
    return sigmoid(intercept + X_out @ weights), float(lam)


def scale_group12(beta: np.ndarray, grades: list[str], gamma: float) -> np.ndarray:
    updated = np.asarray(beta, dtype=float).copy()
    for index, grade in enumerate(grades):
        if str(grade) in {"1", "2"}:
            updated[index] *= gamma
    return updated


def group12_predict(
    X_k: np.ndarray,
    y_k: np.ndarray,
    X_out: np.ndarray,
    beta: np.ndarray,
    grades: list[str],
    folds: list[tuple[np.ndarray, np.ndarray]],
) -> tuple[np.ndarray, float]:
    scored = []
    for gamma in GAMMAS:
        updated = scale_group12(beta, grades, gamma)
        losses = []
        for train, test in folds:
            probability = predict_with_intercept(X_k[train], y_k[train], X_k[test], updated)
            losses.append(brier(y_k[test], probability))
        scored.append((float(np.mean(losses)), gamma, updated))
    scored.sort(key=lambda item: (item[0], item[1]))
    chosen = scored[0]
    return predict_with_intercept(X_k, y_k, X_out, chosen[2]), float(chosen[1])


def interval_probability(
    X_train: np.ndarray,
    lower: np.ndarray,
    upper: np.ndarray,
    X_out: np.ndarray,
    *,
    ecoff_log2: float = 2.0,
    penalty: float = 1.0,
) -> np.ndarray:
    """L2-penalized Gaussian interval model. Returns P(log2 MIC > ecoff)."""
    finite = np.isfinite(lower) | np.isfinite(upper)
    X_fit = np.asarray(X_train, dtype=float)[finite]
    low = np.asarray(lower, dtype=float)[finite]
    high = np.asarray(upper, dtype=float)[finite]
    width = X_fit.shape[1]
    start = np.zeros(width + 2)
    start[-1] = 0.0

    def nll(point: np.ndarray) -> float:
        weights = point[:-2]
        intercept = point[-2]
        sigma = float(np.exp(point[-1]))
        mu = intercept + X_fit @ weights
        point = np.isfinite(low) & np.isfinite(high) & (np.abs(high - low) <= 1e-12)
        censored = ~point
        terms = np.empty(len(mu), dtype=float)
        if np.any(point):
            terms[point] = np.clip(norm.pdf(low[point], loc=mu[point], scale=sigma), 1e-12, None)
        if np.any(censored):
            z_low = np.full(int(censored.sum()), -np.inf)
            z_high = np.full(int(censored.sum()), np.inf)
            low_c = low[censored]
            high_c = high[censored]
            mu_c = mu[censored]
            known_low = np.isfinite(low_c)
            known_high = np.isfinite(high_c)
            z_low[known_low] = (low_c[known_low] - mu_c[known_low]) / sigma
            z_high[known_high] = (high_c[known_high] - mu_c[known_high]) / sigma
            terms[censored] = np.clip(norm.cdf(z_high) - norm.cdf(z_low), 1e-12, 1.0)
        return float(-np.mean(np.log(terms)) + 0.5 * penalty * np.sum(weights**2))

    result = minimize(nll, start, method="L-BFGS-B", options={"maxiter": 40})
    weights = result.x[:-2]
    intercept = result.x[-2]
    sigma = float(np.exp(result.x[-1]))
    mu = intercept + np.asarray(X_out, dtype=float) @ weights
    return 1.0 - norm.cdf((ecoff_log2 - mu) / sigma)
