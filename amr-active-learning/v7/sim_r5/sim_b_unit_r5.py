"""SYNTHETIC ONLY. (1) (b) uncensored parity with oracle Brier. (2) substitution convention for '>c' (stated vs 2c) under heavy censoring.
(3) tail-family confound: logistic truth, M1 aligned-logistic vs (b) Gaussian vs (b) logistic. Linear latent; no real data."""
import numpy as np
from scipy.stats import norm, logistic
from scipy.optimize import minimize
rng=np.random.default_rng(26)
def fit_aft(x,lo,hi,F):
    def nll(p):
        a,b,ls=p; s=np.exp(ls); mu=a+b*x
        return -np.sum(np.log(np.clip(F((hi-mu)/s)-F((lo-mu)/s),1e-300,None)))
    r=minimize(nll,[0.,1.,0.],method="Nelder-Mead",options=dict(xatol=1e-6,fatol=1e-8,maxiter=4000)); return r.x[0],r.x[1],np.exp(r.x[2])
def scenario(LO,HI,a,b,s,ms,fam="normal",n=20000,reps=10):
    rv=norm if fam=="normal" else logistic
    res={}
    for _ in range(reps):
        x=rng.normal(size=n); eps=rng.normal(scale=s,size=n) if fam=="normal" else rng.logistic(scale=s,size=n)
        Y=a+b*x+eps; k=np.ceil(Y)
        lo=np.where(k<=LO,-np.inf,np.where(k>HI,HI,k-1)); hi=np.where(k<=LO,LO,np.where(k>HI,np.inf,k))
        cens=(k<=LO)|(k>HI)
        rep_stated=np.clip(k,LO,HI); rep_2c=np.where(k>HI,HI+1,np.clip(k,LO,HI))   # '>c' -> 2c ; '<=c' -> c both
        tr=np.arange(n)%2==0; te=~tr
        mu_te=lambda A,B: A+B*x[te]
        A,B,S=fit_aft(x[tr],lo[tr],hi[tr],rv.cdf)
        A2,B2,S2=fit_aft(x[tr],lo[tr],hi[tr],norm.cdf)   # M1 forced Gaussian
        betas={}
        for nm,rep in (("stated",rep_stated),("2c",rep_2c)):
            M=np.c_[np.ones(tr.sum()),x[tr]]; be=np.linalg.lstsq(M,rep[tr],rcond=None)[0]; sd=np.std(rep[tr]-M@be); betas[nm]=(be,sd)
        for m in ms:
            if not(LO<m<=HI): continue
            yl=(k[te]>=m).astype(float)    # truth label: reported (uncensored k) >= 2^m
            oracle=1-rv.cdf((m-1-(a+b*x[te]))/s)
            ref=yl.mean()*(1-yl.mean()); bs=lambda p:np.mean((p-yl)**2)
            p1=1-rv.cdf((m-1-mu_te(A,B))/S); p1g=1-norm.cdf((m-1-mu_te(A2,B2))/S2)
            out={"oracle":bs(oracle),"M1_aligned":bs(p1),"M1_gauss":bs(p1g)}
            for nm in ("stated","2c"):
                be,sd=betas[nm]; yh=be[0]+be[1]*x[te]
                out["b_"+nm+"_N"]=bs(1-norm.cdf((m-0.5-yh)/sd))
                out["b_"+nm+"_L"]=bs(1-logistic.cdf((m-0.5-yh)/(sd*np.sqrt(3)/np.pi)))
            out["_ref"]=ref; out["_cens"]=cens.mean()
            res.setdefault(m,[]).append(out)
    return res
def show(title,res):
    print("\n##",title)
    for m,L in res.items():
        mean={k:np.mean([d[k] for d in L]) for k in L[0]}
        ref=mean["_ref"]
        print(f" m={m} cens={mean['_cens']:.2f} oracle={mean['oracle']:.4f} M1={mean['M1_aligned']:.4f} | "+" ".join(f"{k}:{mean[k]:.4f}" for k in mean if k.startswith('b_'))+f" | dBSS(M1-b)/ref: stated_N={(mean['b_stated_N']-mean['M1_aligned'])/ref:.4f} 2c_N={(mean['b_2c_N']-mean['M1_aligned'])/ref:.4f} M1_gauss-vs-2c_N={(mean['b_2c_N']-mean['M1_gauss'])/ref:.4f}")
show("(1) uncensored (LO=-20,HI=20), normal truth, sigma .8", scenario(-20,20,1,1.5,.8,(1,2,3,4)))
show("(2) heavy censoring LO=1,HI=4, normal truth", scenario(1,4,1.5,1.5,.8,(2,3,4)))
show("(3a) family confound: logistic truth, light cens, scale .5", scenario(-1,5,1,1.5,.5,(1,2,3,4),fam="logistic"))
show("(3b) family confound: logistic truth, heavy cens", scenario(1,4,1.5,1.5,.5,(2,3,4),fam="logistic"))
