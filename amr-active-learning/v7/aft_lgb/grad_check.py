# Synthetic only. LightGBM custom interval-censored AFT objective (normal, logistic) gradient/Hessian check.
import numpy as np, lightgbm as lgb
from scipy.stats import norm, logistic
rng = np.random.default_rng(1)

def logpdf_logsf_etc(z, fam):
    if fam == "normal":
        logf = norm.logpdf(z); F = norm.cdf(z); f = np.exp(logf)
        # hazard and derivatives
        lam = f / np.clip(1 - F, 1e-300, None)
        dlogf = -z
    else:
        F = logistic.cdf(z); f = F * (1 - F)
        lam = F  # f/(1-F) = F for logistic
        dlogf = 1 - 2 * F
    return f, F, dlogf

def nll_grad_hess(T, lo, hi, sigma, fam):
    """Negative log interval likelihood per row, and derivatives wrt T.
    Intervals on latent Y: (lo, hi]; lo=-inf or hi=+inf allowed."""
    zl = (lo - T) / sigma; zu = (hi - T) / sigma
    def sf(z):
        return norm.sf(z) if fam == "normal" else logistic.sf(z)
    def cdf(z):
        return norm.cdf(z) if fam == "normal" else logistic.cdf(z)
    def pdf(z):
        return norm.pdf(z) if fam == "normal" else logistic.pdf(z)
    def dlogpdf(z):
        if fam == "normal": return -z
        F = logistic.cdf(z); return 1 - 2 * F
    n = len(T); g = np.zeros(n); h = np.zeros(n); nll = np.zeros(n)
    left = np.isneginf(lo); right = np.isposinf(hi); both = ~(left | right)
    # uncensored / bounded interval: S = cdf(zu) - cdf(zl)
    if both.any():
        i = both; fu = pdf(zu[i]); fl = pdf(zl[i]); S = cdf(zu[i]) - cdf(zl[i])
        S = np.clip(S, 1e-300, None)
        dS = -(fu - fl) / sigma           # dS/dT
        nll[i] = -np.log(S) - np.log(sigma)
        g[i] = -dS / S
        # second derivative
        def dpdf(z):
            return pdf(z) * dlogpdf(z)
        d2S = (dpdf(zu[i]) - dpdf(zl[i])) / sigma**2
        h[i] = -d2S / S + (dS / S)**2
    # left-censored (-inf, hi]: log cdf(zu)
    if left.any():
        i = left; F = np.clip(cdf(zu[i]), 1e-300, None); f = pdf(zu[i])
        nll[i] = -np.log(F)
        dlogF = -f / (F * sigma)          # d/dT log cdf(zu), zu=(hi-T)/sigma
        g[i] = -dlogF
        d2 = -(pdf(zu[i]) * dlogpdf(zu[i])) / sigma**2 / F * (-1)  # placeholder replaced below
        # d/dT [f(zu)] = f'(zu) * (-1/sigma); d/dT (f/F)
        dfzu_dT = pdf(zu[i]) * dlogpdf(zu[i]) * (-1 / sigma)
        dF_dT = -f / sigma
        d_ratio = (dfzu_dT * F - f * dF_dT) / F**2
        # dlogF/dT = (1/F) dF/dT = -f/(F sigma); second: d/dT of that
        h[i] = d_ratio / sigma
    # right-censored (lo, inf): log sf(zl)
    if right.any():
        i = right; S = np.clip(sf(zl[i]), 1e-300, None); f = pdf(zl[i])
        nll[i] = -np.log(S)
        # d/dT log sf(zl) = (1/S) * f(zl) * (1/sigma)  because dzl/dT = -1/sigma and d sf/dz = -f
        dlogS = f / (S * sigma)
        g[i] = -dlogS
        dfzl_dT = pdf(zl[i]) * dlogpdf(zl[i]) * (-1 / sigma)
        dS_dT = f / sigma
        d_ratio = (dfzl_dT * S - f * dS_dT) / S**2
        h[i] = -d_ratio / sigma
    return nll, g, h

# finite-difference check
for fam in ["normal", "logistic"]:
    n = 2000
    T = rng.normal(size=n)
    y = rng.normal(size=n) * 1.3
    k = np.ceil(y)
    lo = k - 1; hi = k.copy()
    kind = rng.integers(0, 3, n)
    lo[kind == 1] = -np.inf   # left-censored
    hi[kind == 2] = np.inf    # right-censored
    sigma = 0.8
    nll, g, h = nll_grad_hess(T, lo, hi, sigma, fam)
    eps = 1e-5
    nll_p = nll_grad_hess(T + eps, lo, hi, sigma, fam)[0]
    nll_m = nll_grad_hess(T - eps, lo, hi, sigma, fam)[0]
    gfd = (nll_p - nll_m) / (2 * eps)
    hfd = (nll_grad_hess(T + eps, lo, hi, sigma, fam)[1] - nll_grad_hess(T - eps, lo, hi, sigma, fam)[1]) / (2 * eps)
    print(fam, "max|g-fd|", np.max(np.abs(g - gfd)), "max|h-fd|", np.max(np.abs(h - hfd)),
          "min h", h.min(), "kinds", np.bincount(kind))
