"""Study F discrimination metrics, the de-leaked rule, and the site intervals.

No cohort labels are read here. Callers pass arrays.
"""

from __future__ import annotations

import numpy as np
from scipy.stats import fisher_exact
from sklearn.metrics import average_precision_score, roc_auc_score

TRUNCATION_WEIGHT_START = 1.0
CLADE_MIN_GROUP = 20


def truncation_weight(codon: int | None, length: int, *, start_loss: bool = False) -> float:
    """Weight 1 - codon/L. A start loss ablates the whole protein."""
    if start_loss or codon is None:
        return TRUNCATION_WEIGHT_START
    if length <= 0:
        return 0.0
    if codon >= length:
        return 0.0
    return float(1.0 - (codon / length))


def clade_marker(
    in_group: int,
    group_size: int,
    outside: int,
    outside_size: int,
    *,
    min_group: int = CLADE_MIN_GROUP,
    inside_min: float = 0.90,
    outside_max: float = 0.10,
) -> bool:
    """Fixed in one genotype group and rare outside it. Labels are not an input."""
    if group_size < min_group or outside_size <= 0:
        return False
    return (in_group / group_size) >= inside_min and (outside / outside_size) <= outside_max


def fisher_catalogued(
    carriers: int,
    carrier_resistant: int,
    source_n: int,
    source_resistant: int,
    *,
    min_carriers: int = 5,
    p_threshold: float = 0.05,
) -> bool:
    """At least five source carriers and a one-sided Fisher test with odds ratio > 1."""
    if carriers < min_carriers or source_n <= carriers:
        return False
    absent = source_n - carriers
    absent_resistant = source_resistant - carrier_resistant
    carrier_susceptible = carriers - carrier_resistant
    absent_susceptible = absent - absent_resistant
    if min(carrier_resistant, carrier_susceptible, absent_resistant, absent_susceptible) < 0:
        return False
    table = [[carrier_resistant, carrier_susceptible], [absent_resistant, absent_susceptible]]
    odds_ratio, p_value = fisher_exact(table, alternative="greater")
    enriched = odds_ratio == np.inf or (np.isfinite(odds_ratio) and odds_ratio > 1.0)
    return bool(enriched and p_value <= p_threshold)


def safe_auroc(y: np.ndarray, scores: np.ndarray) -> float:
    y = np.asarray(y).astype(int)
    if len(np.unique(y)) < 2:
        return float("nan")
    return float(roc_auc_score(y, scores))


def safe_auprc(y: np.ndarray, scores: np.ndarray) -> float:
    y = np.asarray(y).astype(int)
    if len(np.unique(y)) < 2:
        return float("nan")
    return float(average_precision_score(y, scores))


def operating_point(y: np.ndarray, scores: np.ndarray, minimum_specificity: float) -> dict:
    """Lowest threshold whose specificity is at least the required value.

    A higher score is the resistant direction. Specificity falls as the
    threshold falls, so the walk stops at the last threshold that still meets it.
    """
    y = np.asarray(y).astype(int)
    scores = np.asarray(scores, dtype=float)
    n_pos = int((y == 1).sum())
    n_neg = int((y == 0).sum())
    if n_pos == 0 or n_neg == 0:
        return {"sensitivity": None, "specificity": None, "ppv": None, "threshold": None,
                "very_major_error": None, "major_error": None}
    best = {
        "sensitivity": 0.0,
        "specificity": 1.0,
        "ppv": None,
        "threshold": float(np.max(scores) + 1.0),
        "very_major_error": 1.0,
        "major_error": 0.0,
    }
    found = 1.0 + 1e-12 >= minimum_specificity
    for threshold in np.unique(scores)[::-1]:
        called = scores >= threshold
        true_positive = int(np.sum(called & (y == 1)))
        false_positive = int(np.sum(called & (y == 0)))
        specificity = (n_neg - false_positive) / n_neg
        if specificity + 1e-12 < minimum_specificity:
            break
        called_positive = true_positive + false_positive
        best = {
            "sensitivity": true_positive / n_pos,
            "specificity": specificity,
            "ppv": (true_positive / called_positive) if called_positive else None,
            "threshold": float(threshold),
            "very_major_error": (n_pos - true_positive) / n_pos,
            "major_error": false_positive / n_neg,
        }
        found = True
    if not found:
        return {"sensitivity": None, "specificity": None, "ppv": None, "threshold": None,
                "very_major_error": None, "major_error": None}
    return best


def rule_specificity(y: np.ndarray, called_resistant: np.ndarray) -> float:
    y = np.asarray(y).astype(int)
    called = np.asarray(called_resistant).astype(bool)
    negatives = y == 0
    if not np.any(negatives):
        return float("nan")
    return float(np.sum(~called & negatives) / np.sum(negatives))


def site_resample_value(
    lineage: np.ndarray,
    site: np.ndarray,
    y: np.ndarray,
    scores: np.ndarray,
    metric: str,
    *,
    replicates: int = 2000,
    seed: int = 20261114,
) -> dict:
    """Site-resample interval of one score's AUROC or AUPRC."""
    point = safe_auroc(y, scores) if metric == "auroc" else safe_auprc(y, scores)
    lineage = np.asarray(lineage).astype(str)
    site = np.asarray(site).astype(str)
    y = np.asarray(y).astype(int)
    scores = np.asarray(scores, dtype=float)
    groups: dict[str, dict[str, list[int]]] = {}
    for row, (lin, place) in enumerate(zip(lineage, site, strict=True)):
        groups.setdefault(lin, {}).setdefault(place, []).append(row)
    n_sites = sum(len(places) for places in groups.values())
    if n_sites < 5 or not np.isfinite(point):
        return {"point": point if np.isfinite(point) else None, "ci95": [None, None], "n_sites": n_sites, "interval": "too_few_sites"}
    rng = np.random.default_rng(seed)
    draws = []
    packed = {lin: {place: np.asarray(rows, dtype=int) for place, rows in places.items()} for lin, places in groups.items()}
    for _ in range(replicates):
        chosen = []
        for lin, places in packed.items():
            keys = list(places)
            draw = rng.choice(len(keys), size=len(keys), replace=True)
            for index in draw:
                chosen.append(places[keys[index]])
        rows = np.concatenate(chosen)
        if (y[rows] == 1).sum() < 5 or (y[rows] == 0).sum() < 5:
            continue
        value = safe_auroc(y[rows], scores[rows]) if metric == "auroc" else safe_auprc(y[rows], scores[rows])
        if np.isfinite(value):
            draws.append(float(value))
    if not draws:
        return {"point": float(point), "ci95": [None, None], "n_sites": n_sites, "interval": "site_cluster_resample", "n_replicates": 0}
    array = np.asarray(draws)
    return {
        "point": float(point),
        "ci95": [float(np.quantile(array, 0.025)), float(np.quantile(array, 0.975))],
        "n_sites": n_sites,
        "interval": "site_cluster_resample",
        "n_replicates": int(len(array)),
    }


def site_resample_delta(
    lineage: np.ndarray,
    site: np.ndarray,
    y: np.ndarray,
    base: np.ndarray,
    candidate: np.ndarray,
    metric: str,
    *,
    replicates: int = 2000,
    seed: int = 20261114,
    minimum_specificity: float | None = None,
) -> dict:
    """Lineage-stratified site resample of a paired difference, candidate minus baseline."""
    lineage = np.asarray(lineage).astype(str)
    site = np.asarray(site).astype(str)
    y = np.asarray(y).astype(int)
    base = np.asarray(base, dtype=float)
    candidate = np.asarray(candidate, dtype=float)
    groups: dict[str, dict[str, np.ndarray]] = {}
    for row, (lin, place) in enumerate(zip(lineage, site, strict=True)):
        groups.setdefault(lin, {}).setdefault(place, [])
        groups[lin][place].append(row)
    groups = {lin: {place: np.asarray(rows, dtype=int) for place, rows in places.items()} for lin, places in groups.items()}
    n_sites = sum(len(places) for places in groups.values())
    point = _delta(y, base, candidate, metric, minimum_specificity)
    if n_sites < 5:
        return {"point": point, "ci95": [None, None], "n_sites": n_sites, "interval": "too_few_sites", "n_replicates": 0}
    rng = np.random.default_rng(seed)
    draws = []
    lineage_names = list(groups)
    for _ in range(replicates):
        chosen = []
        for lin in lineage_names:
            places = list(groups[lin])
            draw = rng.choice(len(places), size=len(places), replace=True)
            for index in draw:
                chosen.append(groups[lin][places[index]])
        rows = np.concatenate(chosen) if chosen else np.asarray([], dtype=int)
        if len(rows) == 0 or (y[rows] == 1).sum() < 5 or (y[rows] == 0).sum() < 5:
            continue
        value = _delta(y[rows], base[rows], candidate[rows], metric, minimum_specificity)
        if value is not None and np.isfinite(value):
            draws.append(float(value))
    if not draws:
        return {"point": point, "ci95": [None, None], "n_sites": n_sites, "interval": "site_cluster_resample", "n_replicates": 0}
    array = np.asarray(draws, dtype=float)
    return {
        "point": point,
        "ci95": [float(np.quantile(array, 0.025)), float(np.quantile(array, 0.975))],
        "n_sites": n_sites,
        "interval": "site_cluster_resample",
        "n_replicates": int(len(array)),
        "mean": float(array.mean()),
    }


def _delta(y, base, candidate, metric: str, minimum_specificity: float | None) -> float | None:
    if metric == "auroc":
        left, right = safe_auroc(y, base), safe_auroc(y, candidate)
    elif metric == "auprc":
        left, right = safe_auprc(y, base), safe_auprc(y, candidate)
    elif metric == "fixed_sensitivity":
        resistant = np.asarray(y).astype(int) == 1
        if int(resistant.sum()) < 5:
            return None
        left = float(np.mean(base[resistant]))
        right = float(np.mean(candidate[resistant]))
        return float(right - left)
    elif metric == "sensitivity":
        if minimum_specificity is None:
            return None
        left_point = operating_point(y, base, minimum_specificity)
        right_point = operating_point(y, candidate, minimum_specificity)
        left, right = left_point["sensitivity"], right_point["sensitivity"]
        if left is None or right is None:
            return None
    else:
        raise ValueError(metric)
    if not np.isfinite(left) or not np.isfinite(right):
        return None
    return float(right - left)


def wild_sensitivity_delta(
    lineage: np.ndarray,
    site: np.ndarray,
    y: np.ndarray,
    base_call: np.ndarray,
    candidate_call: np.ndarray,
    *,
    replicates: int = 2000,
    seed: int = 20261114,
) -> dict:
    """Wild Rademacher interval of the sensitivity difference at a fixed call.

    The calls are already thresholded. Resistant isolates contribute 1 when
    called resistant. The difference is candidate minus baseline.
    """
    from eval.studye2 import wild_cluster_statistic

    lineage = np.asarray(lineage).astype(str)
    site = np.asarray(site).astype(str)
    y = np.asarray(y).astype(int)
    resistant = y == 1
    packed: dict[str, tuple[int, float, float]] = {}
    for lin, place in sorted(set(zip(lineage[resistant], site[resistant], strict=True))):
        mask = resistant & (lineage == lin) & (site == place)
        packed[f"{lin}|{place}"] = (
            int(mask.sum()),
            float(np.sum(base_call[mask])),
            float(np.sum(candidate_call[mask])),
        )
    summary = wild_cluster_statistic([packed], n_replicates=replicates, seed=seed, kind="difference")
    summary["point"] = None
    if int(resistant.sum()):
        summary["point"] = float(np.mean(candidate_call[resistant]) - np.mean(base_call[resistant]))
    return summary
