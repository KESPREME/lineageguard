# Synthetic only. Zero-censoring parity of (b) under logistic truth.
# (b) is trained on the REPORTED dilution (OLS), so yhat estimates E[reported] = E[latent] + E[ceil(Y)-Y].
import numpy as np
from scipy.stats import logistic, norm
rng=np.random.default_rng(0)
n=400000
x=rng.normal(size=n)
X=np.c_[np.ones(n),x]
def run(fam,s):
    rv = logistic if fam=="logistic" else norm
    eps = rng.logistic(scale=s,size=n) if fam=="logistic" else rng.normal(scale=s,size=n)
    y=1+1.5*x+eps
    rep=np.ceil(y)
    beta=np.linalg.lstsq(X,rep,rcond=None)[0]
    yh=X@beta
    res=rep-yh
    sd=res.std()
    factor = np.sqrt(3)/np.pi if fam=="logistic" else 1.0
    s_b=sd*factor
    print(f"== {fam} truth, scale {s}; reported-latent mean gap {np.mean(rep-y):.4f}; resid sd {sd:.4f}; s_b {s_b:.4f}; true scale {s:.4f}")
    for m in (1,2,3,4):
        poracle=1-rv.cdf((m-1-(1+1.5*x))/s)
        pb=1-rv.cdf((m-0.5-yh)/s_b)
        pb_no=1-rv.cdf((m-0.5-yh)/sd)
        lab=(rep>=m).astype(float)
        bs=lambda p: np.mean((p-lab)**2)
        print(f" m={m} oracle {bs(poracle):.5f} matched {bs(pb):.5f} gap {bs(pb)-bs(poracle):+.5f} | nomatch {bs(pb_no):.5f} gap {bs(pb_no)-bs(poracle):+.5f}")
run("logistic",0.5)
run("normal",0.8)
