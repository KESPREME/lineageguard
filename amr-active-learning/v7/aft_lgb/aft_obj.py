# Synthetic only. Interval-censored AFT negative log-likelihood, gradient and Hessian wrt location T.
# Distributions: normal (scale = SD) and logistic (scale s, SD = s*pi/sqrt(3)), matching XGBoost aft Z conventions.
import numpy as np
from scipy.special import log_ndtr
SQ2PI = np.sqrt(2*np.pi)

def logpdf(z, fam):
    if fam == "normal": return -0.5*z*z - np.log(SQ2PI)
    az = np.abs(z); return -az - 2*np.log1p(np.exp(-az))
def logcdf(z, fam):
    if fam == "normal": return log_ndtr(z)
    return -np.logaddexp(0.0, -z)
def logsf(z, fam): return logcdf(-z, fam)
def dlogpdf_dz(z, fam):
    if fam == "normal": return -z
    return -np.tanh(z/2)

def log_interval(zl, zu, fam):
    """log[F(zu) - F(zl)] for zl < zu, stable."""
    a_cdf = logcdf(zu, fam); a_sf = logsf(zl, fam)
    use_cdf = (zu <= -zl)            # both in lower tail -> subtract CDFs
    out = np.empty_like(zu)
    if use_cdf.any():
        j = use_cdf; d = np.minimum(logcdf(zl[j], fam) - a_cdf[j], -1e-15)
        out[j] = a_cdf[j] + np.log(-np.expm1(d))
    if (~use_cdf).any():
        j = ~use_cdf; d = np.minimum(logsf(zu[j], fam) - a_sf[j], -1e-15)
        out[j] = a_sf[j] + np.log(-np.expm1(d))
    return out

def nll_gh(T, lo, hi, sigma, fam):
    T = np.asarray(T, float); n = len(T)
    zl = (lo - T)/sigma; zu = (hi - T)/sigma
    nll = np.zeros(n); g = np.zeros(n); h = np.zeros(n)
    left = np.isneginf(lo); right = np.isposinf(hi); both = ~(left | right)
    if both.any():
        i = both
        lS = log_interval(zl[i], zu[i], fam)
        fu = np.exp(logpdf(zu[i], fam)); fl = np.exp(logpdf(zl[i], fam))
        S = np.exp(lS)
        # dS/dT = -(fu - fl)/sigma  (dz/dT = -1/sigma)
        dS = -(fu - fl)/sigma
        d2S = (fu*dlogpdf_dz(zu[i], fam) - fl*dlogpdf_dz(zl[i], fam))/sigma**2
        nll[i] = -lS
        g[i] = -dS/S
        h[i] = (dS*dS - d2S*S)/S**2
    if left.any():   # (-inf, hi]
        i = left
        r = np.exp(logpdf(zu[i], fam) - logcdf(zu[i], fam))      # f/F
        dr_dz = r*(dlogpdf_dz(zu[i], fam) - r)
        nll[i] = -logcdf(zu[i], fam)
        g[i] = r/sigma
        h[i] = -dr_dz/sigma**2
    if right.any():  # (lo, inf)
        i = right
        r = np.exp(logpdf(zl[i], fam) - logsf(zl[i], fam))       # f/S
        dr_dz = r*(dlogpdf_dz(zl[i], fam) + r)
        nll[i] = -logsf(zl[i], fam)
        g[i] = -r/sigma
        h[i] = dr_dz/sigma**2
    return nll, g, h

if __name__ == "__main__":
    rng = np.random.default_rng(1); n = 20000
    T = rng.normal(size=n)*2; y = T*0 + rng.normal(size=n)*1.3 + 1.5*rng.normal(size=n)
    k = np.ceil(y); lo = k-1.0; hi = k.copy(); kind = rng.integers(0, 3, n)
    lo[kind == 1] = -np.inf; hi[kind == 2] = np.inf
    names = {0: "bounded", 1: "left", 2: "right"}
    for fam in ["normal", "logistic"]:
        for sigma in [0.5, 0.8, 2.0]:
            nll, g, h = nll_gh(T, lo, hi, sigma, fam); e = 1e-5
            gfd = (nll_gh(T+e, lo, hi, sigma, fam)[0]-nll_gh(T-e, lo, hi, sigma, fam)[0])/(2*e)
            hfd = (nll_gh(T+e, lo, hi, sigma, fam)[1]-nll_gh(T-e, lo, hi, sigma, fam)[1])/(2*e)
            msg = []
            for j in range(3):
                m = kind == j
                msg.append(f"{names[j]}: g {np.nanmax(np.abs(g-gfd)[m]):.1e} h {np.nanmax(np.abs(h-hfd)[m]):.1e} negh {(h[m]<0).sum()} nonfin {(~np.isfinite(h[m])).sum()}")
            print(f"{fam} sigma={sigma} | " + " | ".join(msg))
