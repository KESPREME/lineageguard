"""Endpoint metrics (PLAN_v5 section 4.3)."""
import numpy as np
from sklearn.metrics import average_precision_score, roc_auc_score, brier_score_loss

def nauprc(y, p):
    """Prevalence-normalised AUPRC: (AUPRC - pi)/(1 - pi), unclipped (PLAN_v5 section 4.3)."""
    y = np.asarray(y); pi = float(np.mean(y))
    if pi <= 0 or pi >= 1:
        return np.nan
    ap = average_precision_score(y, p)
    return (ap - pi) / (1.0 - pi)

def auroc(y, p):
    y = np.asarray(y)
    if len(np.unique(y)) < 2:
        return np.nan
    return roc_auc_score(y, p)

def brier(y, p):
    return brier_score_loss(np.asarray(y), np.asarray(p))

def fsr(y, p, thr):
    """Empirical false-susceptible rate: predicted S (p<thr) among truly R."""
    y = np.asarray(y); p = np.asarray(p)
    pos = y == 1
    if pos.sum() == 0:
        return np.nan
    return float(((p < thr) & pos).sum() / pos.sum())

def aulc(budgets, values, horizon=50):
    """Normalised AULC: trapezoid over budgets in [0,horizon] divided by horizon
    (PLAN_v5 section 4.3). NaNs are dropped pairwise."""
    b = np.asarray(budgets, float); v = np.asarray(values, float)
    m = (b <= horizon) & np.isfinite(v)
    b, v = b[m], v[m]
    if len(b) < 2:
        return np.nan
    order = np.argsort(b); b, v = b[order], v[order]
    return float(np.trapz(v, b) / horizon) if hasattr(np, "trapz") else float(np.trapezoid(v, b) / horizon)
