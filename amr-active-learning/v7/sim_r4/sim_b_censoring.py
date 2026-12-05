"""SYNTHETIC ONLY. Claim B stress: M1 (interval AFT, aligned) vs (b) (OLS on bound-as-stated, resid SD, half-dilution offset), by censoring load."""
import numpy as np
from scipy.stats import norm
import importlib.util, sys
spec = importlib.util.spec_from_file_location("s", "sim_interval_alignment.py")
# re-implement minimal pieces to avoid running the module's main loop
from scipy.optimize import minimize
rng = np.random.default_rng(7)
def nll(par, x, lo, hi):
    a, b, ls = par; s = np.exp(ls); mu = a + b*x
    return -np.sum(np.log(np.clip(norm.cdf((hi-mu)/s)-norm.cdf((lo-mu)/s), 1e-300, None)))
def run(LO, HI, a, b, s, ms, n=20000, reps=20, nonlin=False):
    out = {m: [] for m in ms}; cens = []
    for _ in range(reps):
        x = rng.normal(size=n); f = a + b*x + (0.6*np.sin(2*x) if nonlin else 0)
        Y = f + rng.normal(scale=s, size=n); k = np.ceil(Y)
        lo = np.where(k <= LO, -np.inf, np.where(k > HI, HI, k-1)); hi = np.where(k <= LO, LO, np.where(k > HI, np.inf, k))
        rep = np.clip(k, LO, HI); cens.append(np.mean((k <= LO) | (k > HI)))
        tr = np.arange(n) % 2 == 0; te = ~tr
        r = minimize(nll, [0., 1., 0.], args=(x[tr], lo[tr], hi[tr]), method="Nelder-Mead", options=dict(xatol=1e-6, fatol=1e-8, maxiter=4000))
        A_, B_, S_ = r.x[0], r.x[1], np.exp(r.x[2])
        Atr = np.c_[np.ones(tr.sum()), x[tr]]; beta = np.linalg.lstsq(Atr, rep[tr], rcond=None)[0]; sd = np.std(rep[tr]-Atr@beta)
        for m in ms:
            if not (LO < m <= HI): continue
            yl = (rep[te] >= m).astype(float)   # decidable: reported >= 2^m
            p1 = 1-norm.cdf((m-1-(A_+B_*x[te]))/S_); pb = 1-norm.cdf((m-0.5-(beta[0]+beta[1]*x[te]))/sd)
            ref = np.mean(yl)*(1-np.mean(yl))
            out[m].append(((np.mean((pb-yl)**2)-np.mean((p1-yl)**2))/ref))
    return np.mean(cens), {m: (np.mean(v), np.std(v)) for m, v in out.items() if v}
for name, args in {"light cens, linear": (-1,5,1.0,1.5,0.8,(1,2,3,4),20000,20,False),
                   "heavy cens (dev-like), linear": (1,4,1.5,1.5,0.8,(2,3),20000,20,False),
                   "heavy cens, nonlinear truth": (1,4,1.5,1.5,0.8,(2,3),20000,20,True)}.items():
    c, d = run(*args); print(name, "censored share %.2f" % c, "| dBSS (M1 vs b, +=favours M1) mean,sd over reps:", {m: (round(v[0],4), round(v[1],4)) for m, v in d.items()})
