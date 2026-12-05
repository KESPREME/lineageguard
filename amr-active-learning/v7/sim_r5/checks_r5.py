"""SYNTHETIC / METADATA ONLY (no MIC, label or clade_k read). Checks for NEON25 cross-check."""
import numpy as np, itertools
from scipy.stats import t as tdist, nct
rng=np.random.default_rng(25)
# 1. delete-1 jackknife SE of unweighted mean == s/sqrt(G)
for G in (9,6):
    d=rng.normal(size=G); m=d.mean()
    jk=np.sqrt((G-1)/G*sum((np.delete(d,i).mean()-m)**2 for i in range(G)))
    print("G",G,"jackknife SE",jk,"naive SE",d.std(ddof=1)/np.sqrt(G),"diff",abs(jk-d.std(ddof=1)/np.sqrt(G)))
# jackknife for weighted mean (weights n_g): differs
n=np.array([610,576,425,217,112,96,77,77,69.])
d=rng.normal(size=9); w=n/n.sum(); m=(w*d).sum()
jkw=np.sqrt(8/9*sum(((np.delete(n,i)*np.delete(d,i)).sum()/np.delete(n,i).sum()-m)**2 for i in range(9)))
print("weighted-mean jackknife SE",jkw,"naive-weighted-ish",np.sqrt(((w*(d-m))**2).sum()),"unweighted naive",d.std(ddof=1)/3)
# 2. naive percentile bootstrap variance factor
for G in (9,6): print("bootstrap var / (s^2/G) =",(G-1)/G)
# 3. Nadeau-Bengio factors from cluster SIZES (metadata only)
N=n.sum(); print("N",N)
print("c equal-size G=9:",1+9/8)
print("c from sizes, all 9, train=N-n_g:",1+sum(n/(N-n)))
for drop in ([69,77,77],[69,77],[69]):
    keep=[x for x in n if not (x in drop and drop.count(x)>0)] if False else None
def c_from(sizes_elig, N_train_total):
    s=np.array(sizes_elig,float); return 1+sum(s/(N_train_total-s))
el=[610,576,425,217,112,96]  # scenario: 3 smallest ineligible
print("scenario 6 eligible, train uses ALL other clusters (correct):",c_from(el,N))
print("scenario 6 eligible, Neon N_elig formula:",c_from(el,sum(el)), " equal-size 1+6/5 =",1+6/5)
# 4. sign-flip minimum one-sided p and attainable alpha
for G in (9,8,7,6,5): print("G",G,"min sign-flip p",1/2**G, ">0.0125" if 1/2**G>0.0125 else "ok at .0125")
# power G=6..9 for t at .0125 (from r4 table) k=1
for G in (9,7,6): print("t power G",G,"k=1 a=.0125",round(1-nct.cdf(tdist.ppf(1-.0125,G-1),G-1,np.sqrt(G)),2))
