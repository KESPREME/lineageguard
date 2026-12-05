from __future__ import annotations

import math

from scipy.stats import norm


def holm(pvalues: dict[str, float]) -> dict[str, float]:
    """Step-down Holm adjusted p-values. Monotone in the sorted order."""
    ordered = sorted(pvalues.items(), key=lambda item: (item[1], item[0]))
    m = len(ordered)
    adjusted: dict[str, float] = {}
    running = 0.0
    for index, (name, pvalue) in enumerate(ordered):
        value = min(1.0, float(pvalue) * (m - index))
        running = max(running, value)
        adjusted[name] = running
    return adjusted


def normal_power(delta: float, se: float, *, alpha: float = 0.025) -> float:
    """One-sided normal power at effect ``delta``. An approximation, not a result."""
    if se <= 0 or not math.isfinite(se):
        return float("nan")
    z_alpha = float(norm.ppf(1.0 - alpha))
    return float(1.0 - norm.cdf(z_alpha - delta / se))


def classify_outcome(
    *,
    theta_hat: float,
    holm_p: float,
    ci90: tuple[float, float] | list[float],
    ci95: tuple[float, float] | list[float],
    delta: float,
    success_conditions_met: bool,
    alpha: float = 0.025,
) -> str:
    """Section 10.4. A wide interval is inconclusive, not equivalence."""
    low90, high90 = ci90
    _low95, high95 = ci95
    equivalent = low90 > -delta and high90 < delta
    if holm_p < alpha and theta_hat >= delta and success_conditions_met:
        return "superior_practically_important"
    if holm_p < alpha and theta_hat < delta:
        return "superior_below_mei"
    if equivalent:
        return "practically_equivalent"
    if high95 < 0:
        return "inferior"
    return "inconclusive"


def research_go(
    *,
    holm_p: float,
    theta_by_lineage: dict[str, float],
    safety_lower_bounds_ok: bool,
    n_realizations_positive: int,
    n_realizations: int = 5,
    site_exclusion_same_sign: bool,
    alpha: float = 0.025,
) -> dict:
    """Section 11.3. All conditions are required. This does not claim clinical utility."""
    reasons = []
    if not (holm_p < alpha):
        reasons.append("holm_p")
    if not safety_lower_bounds_ok:
        reasons.append("safety")
    if not theta_by_lineage or any(value <= 0 for value in theta_by_lineage.values()):
        reasons.append("direction")
    if n_realizations_positive < 4 or n_realizations < 5:
        reasons.append("realizations")
    if not site_exclusion_same_sign:
        reasons.append("site")
    return {"research_go": not reasons, "failed": reasons}
