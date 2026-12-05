# Synthetic only. Stable interval-censored AFT NLL and derivatives wrt location T (log-space interval probability).
import numpy as np
from scipy.special import log_ndtr, logsumexp
SQ2PI = np.sqrt(2*np.pi)
def _logpdf(z, fam):
    if fam == "normal": return -0.5*z*z - np.log(SQ2PI)
    az = np.abs(z); return -az - 2*np.log1p(np.exp(-az))
def _logcdf(z, fam):
    if fam == "normal": return log_ndtr(z)
    return -np.logaddexp(0.0, -z)
def _logsf(z, fam): return _logcdf(-z, fam)
def _dlogpdf(z, fam):
    if fam == "normal": return -z
    return -np.tanh(z/2)
def _logdiffexp(a, b):  # log(exp(a)-exp(b)), a>b
    return a + np.log1p(-np.exp(np.minimum(b - a, -1e-300)))
def nll_gh(T, lo, hi, sigma, fam):
    T = np.asarray(T, float); n = len(T)
    zl = (lo - T)/sigma; zu = (hi - T)/sigma
    nll = np.zeros(n); g = np.zeros(n); h = np.zeros(n)
    left = np.isneginf(lo); right = np.isposinf(hi); both = ~(left | right)
    if both.any():
        i = both
        a = _logcdf(zu[i], fam); b = _logcdf(zl[i], fam)
        lS = _logdiffexp(a, b)
        # d lS / dT
        lfu = _logpdf(zu[i], fam) - np.log(sigma); lfl = _logpdf(zl[i], fam) - np.log(sigma)
        # dS/dT = -(fu - fl)/sigma already in lfu? fu here pdf(zu); dz/dT=-1/sigma
        # log|fu/sigma| etc with signs: fu-fl > 0? not always. Use signed via logs of each.
        pu = np.exp(lfu); pl = np.exp(lfl)
        dS = -(pu - pl)                      # dS/dT, S probability
        # d2S/dT2
        d2S = (pu*np.asarray(_dlogpdf(zu[i], fam))*(-1/sigma) - pl*np.asarray(_dlogpdf(zl[i], fam))*(-1/sigma))
        S = np.exp(lS)
        nll[i] = -lS - np.log(sigma)
        g[i] = -dS/S
        h[i] = -(d2S*S - dS*dS)/S**2
    if left.any():
        i = left
        lF = _logcdf(zu[i], fam); lf = _logpdf(zu[i], fam)
        r = np.exp(lf - lF)                  # f/F
        dr_dz = r*(_dlogpdf(zu[i], fam) - r)  # d(f/F)/dz
        nll[i] = -lF
        g[i] = r/sigma
        h[i] = -dr_dz/sigma**2
    if right.any():
        i = right
        lS = _logsf(zl[i], fam); lf = _logpdf(zl[i], fam)
        r = np.exp(lf - lS)                  # f/S hazard
        dr_dz = r*(_dlogpdf(zl[i], fam) + r)
        nll[i] = -lS
        g[i] = -r/sigma
        h[i] = -dr_dz/sigma**2
    return nll, g, h
if __name__ == "__main__":
    rng = np.random.default_rng(1); n = 5000
    T = rng.normal(size=n)*2; y = rng.normal(size=n)*1.3; k = np.ceil(y)
    lo = k-1.0; hi = k.copy(); kind = rng.integers(0, 3, n)
    lo[kind == 1] = -np.inf; hi[kind == 2] = np.inf
    for fam in ["normal", "logistic"]:
        for sigma in [0.5, 0.8, 2.0]:
            nll, g, h = nll_gh(T, lo, hi, sigma, fam); e = 1e-5
            gfd = (nll_gh(T+e, lo, hi, sigma, fam)[0]-nll_gh(T-e, lo, hi, sigma, fam)[0])/(2*e)
            hfd = (nll_gh(T+e, lo, hi, sigma, fam)[1]-nll_gh(T-e, lo, hi, sigma, fam)[1])/(2*e)
            print(f"{fam} sigma={sigma}: max|g-fd|={np.max(np.abs(g-gfd)):.2e} max|h-fd|={np.max(np.abs(h-hfd)):.2e} min h={h.min():.2e} finite={np.isfinite(g).all() and np.isfinite(h).all()}")
