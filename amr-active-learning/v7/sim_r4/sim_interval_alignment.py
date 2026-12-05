"""SYNTHETIC ONLY. No real data. Checks interval encoding vs cutoff alignment (r3 sec 2) and (b) mapping.
Model: latent Y = a + b x + N(0, s) on log2 scale. Two-fold dilution: reported k = ceil(Y) (Y in (k-1,k]),
clipped at panel limits LO, HI (left/right censored). Event 'reported >= r=2^m' is  Y > m-1."""
import numpy as np
from scipy.optimize import minimize
from scipy.stats import norm
rng = np.random.default_rng(20261203)
LO, HI = -1, 5          # panel: <=2^-1 ... >2^5 (log2 units); judgement values for synthetic only
def simulate(n, a=1.0, b=1.5, s=0.8):
    x = rng.normal(size=n); Y = a + b*x + rng.normal(scale=s, size=n)
    k = np.ceil(Y)
    lo = np.where(k <= LO, -np.inf, np.where(k > HI, HI, k-1))   # interval (lo, hi]
    hi = np.where(k <= LO, LO, np.where(k > HI, np.inf, k))
    rep = np.clip(k, LO, HI+1)  # reported value as a number (bound substitution)
    return x, Y, lo, hi, rep
def nll(par, x, lo, hi):
    a, b, ls = par; s = np.exp(ls); mu = a + b*x
    pl = norm.cdf((lo-mu)/s); ph = norm.cdf((hi-mu)/s)
    return -np.sum(np.log(np.clip(ph-pl, 1e-300, None)))
def fit_aft(x, lo, hi):
    r = minimize(nll, [0., 1., 0.], args=(x, lo, hi), method="Nelder-Mead", options=dict(xatol=1e-6, fatol=1e-8, maxiter=4000))
    return r.x[0], r.x[1], np.exp(r.x[2])
def brier(p, y): return np.mean((p-y)**2)
def calib(p, y):
    from scipy.special import logit
    z = logit(np.clip(p, 1e-6, 1-1e-6)); X = np.c_[np.ones_like(z), z]; th = np.zeros(2)
    for _ in range(50):
        q = 1/(1+np.exp(-X@th)); W = q*(1-q); th += np.linalg.solve(X.T@(X*W[:,None])+1e-9*np.eye(2), X.T@(y-q))
    return th  # intercept, slope
rows = []
for rep_i in range(20):
    n = 20000
    x, Y, lo, hi, rep = simulate(n)
    for fold in range(2):          # two-fold: train on one half, test on the other
        tr = np.arange(n) % 2 == fold; te = ~tr
        a, b, s = fit_aft(x[tr], lo[tr], hi[tr])           # correct encoding (r3)
        a_x, b_x, s_x = fit_aft(x[tr], np.where(np.isfinite(lo[tr]), lo[tr]+1, lo[tr]), np.where(np.isfinite(hi[tr]), hi[tr]+1, hi[tr]))  # wrong: intervals shifted up by 1 (k, k+1]
        # (b): OLS on reported value, in-sample residual SD
        A = np.c_[np.ones(tr.sum()), x[tr]]; beta = np.linalg.lstsq(A, rep[tr], rcond=None)[0]
        res_sd = np.std(rep[tr]-A@beta)
        for m in (1, 2, 3, 4):     # r = 2^m ; label = reported >= r  <=> reported k >= m
            ylab = (rep[te] >= m).astype(float)
            mu = a + b*x[te]
            p_aligned = 1 - norm.cdf((m-1-mu)/s)               # r3: P(Y > m-1)
            p_naive   = 1 - norm.cdf((m-mu)/s)                 # misaligned: P(Y > m)
            mu_x = a_x + b_x*x[te]; p_wrongenc = 1 - norm.cdf((m-1-mu_x)/s_x)
            mub = beta[0]+beta[1]*x[te]
            p_b_nocc = 1 - norm.cdf((m-mub)/res_sd)           # (b) no continuity offset
            p_b_cc   = 1 - norm.cdf((m-0.5-mub)/res_sd)       # (b) half-dilution offset
            pt = 1 - norm.cdf((m-1-(1.0+1.5*x[te]))/0.8)      # oracle (true mu, sigma)
            rows.append((m, brier(p_aligned,ylab), brier(p_naive,ylab), brier(p_wrongenc,ylab), brier(p_b_nocc,ylab), brier(p_b_cc,ylab), brier(pt,ylab),
                         np.mean(p_aligned)-ylab.mean(), np.mean(p_naive)-ylab.mean(), np.mean(p_b_nocc)-ylab.mean(), np.mean(p_b_cc)-ylab.mean(),
                         calib(p_aligned,ylab)[1], calib(p_naive,ylab)[1], res_sd, s))
R = np.array(rows)
print("20 reps x 2 folds, n=20000 per rep, synthetic. true sigma=0.8; mean of (b) in-sample resid SD, mean AFT sigma:", R[:,13].mean().round(3), R[:,14].mean().round(3))
print("m(r=2^m) | Brier: oracle, aligned(r3), naive cutoff Y>m, wrong-enc, (b) no-offset, (b) offset0.5 | mean(p)-prev: aligned, naive, b-no, b-off | calib slope: aligned, naive")
for m in (1,2,3,4):
    q = R[R[:,0]==m]
    print(m, "|", *[f"{v:.4f}" for v in (q[:,6].mean(), q[:,1].mean(), q[:,2].mean(), q[:,3].mean(), q[:,4].mean(), q[:,5].mean())], "|",
          *[f"{v:+.4f}" for v in (q[:,7].mean(), q[:,8].mean(), q[:,9].mean(), q[:,10].mean())], "|", *[f"{v:.3f}" for v in (q[:,11].mean(), q[:,12].mean())])
