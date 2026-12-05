# Synthetic only. Analytic d/dT and d2/dT2 of interval-censored AFT negative log-likelihood.
import numpy as np
from scipy.stats import norm, logistic
def pdf(z,fam): return norm.pdf(z) if fam=="normal" else logistic.pdf(z)
def cdf(z,fam): return norm.cdf(z) if fam=="normal" else logistic.cdf(z)
def sf(z,fam): return norm.sf(z) if fam=="normal" else logistic.sf(z)
def dlogpdf(z,fam):
    if fam=="normal": return -z
    F=logistic.cdf(z); return 1-2*F
def nll_gh(T,lo,hi,sigma,fam):
    T=np.asarray(T,float); n=len(T)
    zl=(lo-T)/sigma; zu=(hi-T)/sigma
    nll=np.zeros(n); g=np.zeros(n); h=np.zeros(n)
    left=np.isneginf(lo); right=np.isposinf(hi); both=~(left|right)
    if both.any():
        i=both; fu=pdf(zu[i],fam); fl=pdf(zl[i],fam)
        S=np.clip(cdf(zu[i],fam)-cdf(zl[i],fam),1e-300,None)
        dS=-(fu-fl)/sigma
        d2S=(fu*dlogpdf(zu[i],fam)-fl*dlogpdf(zl[i],fam))/sigma**2
        nll[i]=-np.log(S)-np.log(sigma); g[i]=-dS/S; h[i]=-(d2S*S-dS*dS)/S**2
    if left.any():  # (-inf, hi]: log F(zu)
        i=left; F=np.clip(cdf(zu[i],fam),1e-300,None); f=pdf(zu[i],fam)
        dF=-f/sigma; d2F=f*dlogpdf(zu[i],fam)/sigma**2
        nll[i]=-np.log(F); g[i]=-dF/F; h[i]=-(d2F*F-dF*dF)/F**2
    if right.any():  # (lo, inf): log S(zl)
        i=right; S=np.clip(sf(zl[i],fam),1e-300,None); f=pdf(zl[i],fam)
        dS=f/sigma; d2S=-f*dlogpdf(zl[i],fam)/sigma**2
        nll[i]=-np.log(S); g[i]=-dS/S; h[i]=-(d2S*S-dS*dS)/S**2
    return nll,g,h
if __name__=="__main__":
    rng=np.random.default_rng(1); n=3000
    T=rng.normal(size=n); y=rng.normal(size=n)*1.3; k=np.ceil(y)
    lo=k-1.0; hi=k.copy(); kind=rng.integers(0,3,n)
    lo[kind==1]=-np.inf; hi[kind==2]=np.inf
    for fam in ["normal","logistic"]:
        for sigma in [0.5,0.8,2.0]:
            nll,g,h=nll_gh(T,lo,hi,sigma,fam); e=1e-5
            gfd=(nll_gh(T+e,lo,hi,sigma,fam)[0]-nll_gh(T-e,lo,hi,sigma,fam)[0])/(2*e)
            hfd=(nll_gh(T+e,lo,hi,sigma,fam)[1]-nll_gh(T-e,lo,hi,sigma,fam)[1])/(2*e)
            print(f"{fam} sigma={sigma}: max|g-fd|={np.max(np.abs(g-gfd)):.2e} max|h-fd|={np.max(np.abs(h-hfd)):.2e} min h={h.min():.2e}")
