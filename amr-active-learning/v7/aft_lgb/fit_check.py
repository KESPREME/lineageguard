# Synthetic only. Does the LightGBM custom interval-censored AFT objective recover a known latent location?
import numpy as np, lightgbm as lgb
from scipy.stats import norm, logistic
from aft_obj import nll_gh
rng = np.random.default_rng(7)
def make(n, fam, s):
    X = rng.normal(size=(n, 5))
    mu = 1.0 + 1.2*X[:, 0] - 0.8*X[:, 1] + 0.6*np.sin(2*X[:, 2])
    eps = rng.normal(scale=s, size=n) if fam == "normal" else rng.logistic(scale=s, size=n)
    y = mu + eps
    k = np.ceil(y)                      # reported dilution; latent in (k-1, k]
    lo = k - 1.0; hi = k.copy()
    u = rng.random(n)
    lo[u < 0.25] = -np.inf              # 25% left-censored "<= k"
    hi[(u >= 0.25) & (u < 0.5)] = np.inf # 25% right-censored "> k-? ": use (k, inf)
    lo[(u >= 0.25) & (u < 0.5)] = k[(u >= 0.25) & (u < 0.5)]
    return X, mu, lo, hi
def fit(X, lo, hi, sigma, fam, init, rounds=300):
    def fobj(preds, ds):
        _, g, h = nll_gh(preds + init, lo, hi, sigma, fam)
        return g, np.maximum(h, 1e-6)
    ds = lgb.Dataset(X, label=np.zeros(len(X)), free_raw_data=False)
    params = dict(objective=fobj, learning_rate=0.05, max_depth=3, num_leaves=8, min_data_in_leaf=20,
                  verbose=-1, seed=0, deterministic=True, num_threads=2)
    return lgb.train(params, ds, num_boost_round=rounds)
for fam in ["normal", "logistic"]:
    s = 0.7
    X, mu, lo, hi = make(6000, fam, s)
    Xte, mute, _, _ = make(20000, fam, s)
    init = 0.0
    b = fit(X, lo, hi, s, fam, init)
    pred = b.predict(Xte) + init
    # oracle and null
    rmse = np.sqrt(np.mean((pred - mute)**2)); base = np.sqrt(np.mean((mute.mean() - mute)**2))
    corr = np.corrcoef(pred, mute)[0, 1]
    print(f"{fam}: RMSE(pred vs true mu) {rmse:.4f}; null RMSE {base:.4f}; corr {corr:.4f}; mean bias {np.mean(pred-mute):+.4f}")
