# Synthetic only. Censoring from panel limits (correct), check location bias of LightGBM custom AFT.
import numpy as np, lightgbm as lgb
from aft_obj import nll_gh
rng = np.random.default_rng(11)
def make(n, fam, s, L=1, U=5):
    X = rng.normal(size=(n, 5))
    mu = 3.0 + 1.2*X[:, 0] - 0.8*X[:, 1] + 0.6*np.sin(2*X[:, 2])
    eps = rng.normal(scale=s, size=n) if fam == "normal" else rng.logistic(scale=s, size=n)
    y = mu + eps
    k = np.ceil(y)
    lo = k - 1.0; hi = k.copy()
    lowpanel = k <= L; highpanel = k >= U
    lo[lowpanel] = -np.inf; hi[lowpanel] = L          # "<= L"
    hi[highpanel] = np.inf; lo[highpanel] = U         # "> U"
    return X, mu, lo, hi, (lowpanel | highpanel).mean()
def fit(X, lo, hi, sigma, fam, rounds=300):
    def fobj(preds, ds):
        _, g, h = nll_gh(preds, lo, hi, sigma, fam)
        return g, np.maximum(h, 1e-6)
    ds = lgb.Dataset(X, label=np.zeros(len(X)), free_raw_data=False)
    params = dict(objective=fobj, learning_rate=0.05, max_depth=3, num_leaves=8, min_data_in_leaf=20,
                  verbose=-1, seed=0, deterministic=True, num_threads=2)
    return lgb.train(params, ds, num_boost_round=rounds)
for fam in ["normal", "logistic"]:
    s = 0.7
    X, mu, lo, hi, cens = make(6000, fam, s)
    Xte, mute, _, _, _ = make(20000, fam, s)
    b = fit(X, lo, hi, s, fam)
    p = b.predict(Xte)
    print(f"panel-censored {fam}: censored share {cens:.2f}; bias {np.mean(p-mute):+.4f}; rmse {np.sqrt(np.mean((p-mute)**2)):.4f}; corr {np.corrcoef(p,mute)[0,1]:.4f}")
