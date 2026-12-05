import numpy as np
from scipy.stats import nct, t
def pw(G, alpha, k):   # k=(margin+true diff)/SD ; one-sided NI/superiority t test on G cluster-level numbers
    return 1-nct.cdf(t.ppf(1-alpha, G-1), G-1, k*np.sqrt(G))
print("r3 check, margin .02, true diff 0, G=9")
for a in (.025,.0125):
    print(a, [round(pw(9,a,.02/sd),2) for sd in (.02,.03,.05)])
print("margin .02, true diff -.01 (G=9, a=.025):", [round(pw(9,.025,.01/sd),2) for sd in (.02,.03,.05)])
print("margin .03, true diff 0 (G=9,a=.025):", [round(pw(9,.025,.03/sd),2) for sd in (.02,.03,.05)])
ks=[.5,.75,1,1.25,1.5,2]
for G in (9,8,7,6):
    for a in (.025,.0125):
        print(f"G={G} alpha={a}: k={ks} power=", [round(pw(G,a,k),2) for k in ks])
f = 1+9/8  # Nadeau-Bengio factor 1/J + n_te/n_tr over 1/J with J=G=9, n_te/n_tr=1/8 (equal folds): variance x
print("NB-style variance inflation (equal-size folds, G=9):", round(f,3), "SE x", round(np.sqrt(f),3))
print("power with SD inflated by sqrt(f), G=9, a=.025, margin .02 true 0:", [round(pw(9,.025,.02/(sd*np.sqrt(f))),2) for sd in (.02,.03,.05)])
print("same, a=.0125:", [round(pw(9,.0125,.02/(sd*np.sqrt(f))),2) for sd in (.02,.03,.05)])
print("margin .03 BSS leg, a=.0125, true 0, G=9, SD(dBSS)=.02,.03,.05:", [round(pw(9,.0125,.03/sd),2) for sd in (.02,.03,.05)])
print("same with NB inflation:", [round(pw(9,.0125,.03/(sd*np.sqrt(f))),2) for sd in (.02,.03,.05)])
# IUT upper bound: min of two powers; if independent-ish worst-case product
a1=pw(9,.0125,.02/.03); a2=pw(9,.0125,.03/.03)
print("IUT example SD(dAUC)=.03, SD(dBSS)=.03: min=",round(min(a1,a2),2),"product(indep.)=",round(a1*a2,2))
# C1 bound check: d(1)-d(0)=2(p2-p1)
rng=np.random.default_rng(1); p1,p2=rng.uniform(size=1000),rng.uniform(size=1000)
d0=p1**2-p2**2; d1=(p2-p1)*(2-p1-p2); print("max |(d1-d0) - 2(p2-p1)|:", np.abs((d1-d0)-2*(p2-p1)).max())
# direct check: BS diff when y=1: (1-p1)^2-(1-p2)^2 equals d1
print("direct y=1 check:", np.abs(((1-p1)**2-(1-p2)**2)-d1).max())
