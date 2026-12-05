# Synthetic only. Panel-limit censoring defined on the latent value; compare custom LightGBM AFT vs scipy MLE linear AFT.
import numpy as np, lightgbm as lgb
from scipy.optimize import minimize
from scipy.stats import norm, logistic
from aft_obj import nll_gh
rng = np.random.default_rng(5)
def sim(n, fam, s, L=2.0, U=4.0):
    X = rng.normal(size=(n, 3))
    mu = 3.0 + 1.0*X[:, 0] - 0.7*X[:, 1]
    eps = rng.normal(scale=s, size=n) if fam == "normal" else rng.logistic(scale=s, size=n)
    y = mu + eps
    k = np.ceil(y)
    lo = k - 1.0; hi = k.copy()
    left = y <= L; right = y > U
    lo[left] = -np.inf; hi[left] = L
    lo[right] = U; hi[right] = np.inf
    return X, mu, lo, hi, (left | right).mean()
def mle(X, lo, hi, sigma, fam):
    Xd = np.c_[np.ones(len(X)), X]
    def obj(b): return nll_gh(Xd @ b, lo, hi, sigma, fam)[0].sum()
    r = minimize(obj, np.zeros(Xd.shape[1]), method="Nelder-Mead", options=dict(maxiter=20000, xatol=1e-8, fatol=1e-8))
    return Xd @ r.x
def lgbm(X, lo, hi, sigma, fam, rounds=300):
    def fobj(preds, ds):
        _, g, h = nll_gh(preds, lo, hi, sigma, fam)
        return g, np.maximum(h, 1e-6)
    ds = lgb.Dataset(X, label=np.zeros(len(X)), free_raw_data=False)
    return lgb.train(dict(objective=fobj, learning_rate=0.05, max_depth=3, num_leaves=8, min_data_in_leaf=20, verbose=-1, seed=0, deterministic=True, num_threads=2), ds, num_boost_round=rounds).predict(X)
for fam in ["normal", "logistic"]:
    s = 0.7
    X, mu, lo, hi, c = sim(8000, fam, s)
    pm = mle(X, lo, hi, s, fam); pb = lgbm(X, lo, hi, s, fam)
    print(f"{fam}: censored {c:.2f} | linear MLE bias {np.mean(pm-mu):+.4f} rmse {np.sqrt(np.mean((pm-mu)**2)):.4f} | LightGBM bias {np.mean(pb-mu):+.4f} rmse {np.sqrt(np.mean((pb-mu)**2)):.4f}")
