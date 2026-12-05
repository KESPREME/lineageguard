# Synthetic only. Is the +0.18 location bias from boosting shrinkage or from the censoring mix?
import numpy as np
from fit_check import make, fit

for fam in ["normal","logistic"]:
    s=0.7
    X,mu,lo,hi=make(6000,fam,s); Xte,mute,_,_=make(20000,fam,s)
    for rounds in [300,1500]:
        b=fit(X,lo,hi,s,fam,0.0,rounds=rounds)
        p=b.predict(Xte)
        print(f"censored-mix {fam} rounds={rounds}: bias {np.mean(p-mute):+.4f} rmse {np.sqrt(np.mean((p-mute)**2)):.4f}")
    # uncensored exact intervals of tiny width around y: use bounded (k-1,k]
    rng=np.random.default_rng(3)
    lo2=np.where(np.isfinite(lo)&np.isfinite(hi),lo,lo); 
