# Synthetic illustration only (not CRyPTIC data). Seed fixed.
import numpy as np
def brentq(f,a,b):
    for _ in range(200):
        m=(a+b)/2
        if f(a)*f(m)<=0: b=m
        else: a=m
    return (a+b)/2
rng=np.random.default_rng(20261110)
n,p=20000,40
X=(rng.random((n,p))<rng.uniform(0.02,0.3,p)).astype(float)
beta=np.r_[np.full(5,3.0),rng.normal(0.4,0.3,p-5)]   # 5 'Group1/2-like' strong, 35 weak positive
b0=-4.5
sig=lambda z:1/(1+np.exp(-z))
y=(rng.random(n)<sig(b0+X@beta)).astype(float)
def stats(b0_,b_):
    z=b0_+X@b_; pr=sig(z); return z.mean(), pr.mean(), np.mean((pr-y)**2)
print("source prevalence %.4f"%y.mean())
print("unedited      mean logit %.3f  mean prob %.4f  Brier %.4f"%stats(b0,beta))
s=np.ones(p); s[5:]=0.5; b2=beta*s
print("shrunk, b0 fixed  mean logit %.3f  mean prob %.4f  Brier %.4f"%stats(b0,b2))
xbar=X.mean(0); b0g=b0+np.sum((beta-b2)*xbar)
print("Gemini mean-logit corr  mean logit %.3f  mean prob %.4f  Brier %.4f"%stats(b0g,b2))
# intercept-only refit (MLE score eq: sum(y-p)=0 with offset X@b2)
b0r=brentq(lambda c: np.sum(y-sig(c+X@b2)),-20,20)
print("intercept refit (source) mean logit %.3f  mean prob %.4f  Brier %.4f"%stats(b0r,b2))
# target with different prevalence (shifted variant frequencies): source-only corrections do not guarantee target calibration
Xt=(rng.random((n,p))<rng.uniform(0.02,0.5,p)).astype(float)
yt=(rng.random(n)<sig(b0+Xt@beta)).astype(float)
for name,c in [("b0 fixed",b0),("Gemini",b0g),("refit",b0r)]:
    pr=sig(c+Xt@b2); print("target %-8s prev %.4f mean prob %.4f Brier %.4f"%(name,yt.mean(),pr.mean(),np.mean((pr-yt)**2)))
