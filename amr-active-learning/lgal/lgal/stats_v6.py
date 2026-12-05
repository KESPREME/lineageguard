"""v6.0 confirmatory-style statistics for the evaluation (PLAN_v6.0 §8).
Not used by the headroom screen. Primary estimand is the conditional split-average."""
from __future__ import annotations
import math
import numpy as np
from scipy import stats as spstats
from .metrics import aulc, nauprc

T_CRIT_59 = float(spstats.t.ppf(0.95, 59))  # 1.671...


def seed_pair_means(cell_diffs, pair_of_cell, equal_weight="pair"):
    """cell_diffs: dict (cell, seed) -> {b: AULC_LICA - AULC_b}
    pair_of_cell: cell -> pair key
    Returns D[seed][b] equal-weight per pair (default) or per cell.
    """
    seeds = sorted({s for (_, s) in cell_diffs})
    baselines = sorted({b for d in cell_diffs.values() for b in d})
    out = {}
    for s in seeds:
        out[s] = {}
        for b in baselines:
            by_pair = {}
            for (c, ss), dd in cell_diffs.items():
                if ss != s or b not in dd:
                    continue
                by_pair.setdefault(pair_of_cell[c], []).append(dd[b])
            if not by_pair:
                out[s][b] = np.nan
                continue
            if equal_weight == "pair":
                out[s][b] = float(np.mean([np.mean(v) for v in by_pair.values()]))
            else:
                vals = [x for v in by_pair.values() for x in v]
                out[s][b] = float(np.mean(vals))
    return out, baselines


def paired_t_onesided(d):
    d = np.asarray(d, float)
    d = d[np.isfinite(d)]
    n = len(d)
    if n < 2:
        return dict(n=n, mean=np.nan, se=np.nan, t=np.nan, p=np.nan, reject=False)
    mean = float(d.mean()); se = float(d.std(ddof=1) / math.sqrt(n))
    t = mean / se if se > 0 else np.inf
    p = float(1 - spstats.t.cdf(t, n - 1))
    crit = float(spstats.t.ppf(0.95, n - 1))
    return dict(n=n, mean=mean, se=se, t=float(t), p=p, reject=bool(t > crit), crit=crit)


def nadeau_bengio_t(d, rho=0.30 / 0.70):
    """Corrected resampled t-test, variance factor (1/S + n_test/n_train)."""
    d = np.asarray(d, float)
    d = d[np.isfinite(d)]
    n = len(d)
    if n < 2:
        return dict(n=n, mean=np.nan, se=np.nan, t=np.nan, p=np.nan, reject=False, rho=rho)
    mean = float(d.mean())
    s = float(d.std(ddof=1))
    se = s * math.sqrt(1 / n + rho)
    t = mean / se if se > 0 else np.inf
    p = float(1 - spstats.t.cdf(t, n - 1))
    crit = float(spstats.t.ppf(0.95, n - 1))
    return dict(n=n, mean=mean, se=se, t=float(t), p=p, reject=bool(t > crit), crit=crit, rho=rho)


def primary_iut(D_seed, bar=0.02, alpha=0.05):
    """D_seed: {seed: {b: D}}. Dual gate: all b reject H0: Δ<=0 and mean >= bar."""
    seeds = sorted(D_seed)
    baselines = sorted({b for s in seeds for b in D_seed[s]})
    per = {}
    for b in baselines:
        d = np.array([D_seed[s][b] for s in seeds], float)
        tt = paired_t_onesided(d)
        per[b] = {**tt, "bar_ok": bool(tt["mean"] >= bar and np.isfinite(tt["mean"]))}
        lo = tt["mean"] - tt["crit"] * tt["se"] if np.isfinite(tt["se"]) else np.nan
        per[b]["ci_lo"] = lo
    met = all(per[b]["reject"] and per[b]["bar_ok"] for b in baselines)
    sig_below = all(per[b]["reject"] for b in baselines) and not met
    outcome = "met" if met else ("significant but below bar" if sig_below else "not met")
    return dict(per_baseline=per, outcome=outcome, met=met)


def pair_iut_p(p_by_b):
    """p_p = max_b p_{p,b}."""
    return float(max(p_by_b.values())) if p_by_b else 1.0


def holm(pvals, alpha=0.05):
    """Return dict key -> reject. pvals is {key: p}."""
    items = sorted(pvals.items(), key=lambda kv: kv[1])
    m = len(items)
    out = {k: False for k, _ in items}
    for i, (k, p) in enumerate(items):
        if p <= alpha / (m - i):
            out[k] = True
        else:
            break
    return out


def labels_to_target(curve, full_pool, grid=(0, 10, 20, 30, 40, 50), frac=0.90, censor=60):
    """Smallest B in grid at which nAUPRC reaches frac of full-pool nAUPRC; else censor.
    Returns (L, censored). If full_pool <= 0, returns (None, None) meaning exclude."""
    if full_pool is None or not np.isfinite(full_pool) or full_pool <= 0:
        return None, None
    target = frac * full_pool
    for B in grid:
        v = curve.get(B)
        if v is not None and np.isfinite(v) and v >= target:
            return int(B), False
    return int(censor), True
