"""Expected Predictive Information Gain (Bickford Smith et al. 2023), binary case.

Computed on the 5 LightGBM committee members only (PLAN_v5 section 2.1/2.2a).
Predictive targets x* are drawn from the unlabelled pool. Returns raw EPIG per
candidate; rank-normalisation to u-tilde is done by the caller.
"""
import numpy as np

def epig(member_probs_cand, member_probs_xstar):
    """member_probs_cand: (K, n) P(y=1); member_probs_xstar: (K, m) P(y*=1)."""
    eps = 1e-9
    K = member_probs_cand.shape[0]
    pc1 = np.clip(member_probs_cand, eps, 1 - eps)   # (K,n)
    ps1 = np.clip(member_probs_xstar, eps, 1 - eps)  # (K,m)
    # marginals
    px1 = pc1.mean(0); px0 = 1 - px1                  # (n,)
    ps1m = ps1.mean(0); ps0m = 1 - ps1m              # (m,)
    out = np.zeros(pc1.shape[1])
    for cy, pcy in [(1, pc1), (0, 1 - pc1)]:
        for sy, psy in [(1, ps1), (0, 1 - ps1)]:
            joint = (pcy[:, :, None] * psy[:, None, :]).mean(0)   # (n,m)
            pm = (px1 if cy == 1 else px0)[:, None] * (ps1m if sy == 1 else ps0m)[None, :]
            joint = np.clip(joint, eps, None); pm = np.clip(pm, eps, None)
            out += (joint * np.log(joint / pm)).mean(1)
    return out  # (n,)

def rank_norm(x):
    """Percentile rank / len, in (0,1] (PLAN_v5 section 2.2a)."""
    x = np.asarray(x, float)
    order = np.argsort(np.argsort(x))
    return (order + 1) / len(x)
