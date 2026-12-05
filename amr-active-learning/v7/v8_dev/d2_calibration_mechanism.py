# v8_dev D2: post-hoc exploratory diagnostics from SAVED v7 LOCO predictions (no refit). Held-out labels used ONLY for description.
import pandas as pd, numpy as np, json, math
B='/workspace/lineageguard/al_redesign/v7'
V=pd.read_csv(f'{B}/loco/results_primary/heldout_vector_level.csv',dtype={'genome_id':str})
E=pd.read_csv(f'{B}/loco/eligibility_table.csv'); E=E[E.role=='primary']
X=pd.read_csv(f'{B}/loco/data/X_eval2259.csv.gz',index_col=0,dtype={0:str}); X.index=X.index.astype(str)
def has(pat): 
    c=[k for k in X.columns if any(k.startswith(p) for p in pat)]; return X[c].sum(axis=1)>0 if c else pd.Series(False,index=X.index)
G=pd.DataFrame(index=X.index)
G['aac6Ib']=has(["aac(6')-Ib"]); G['ant2Ia']=has(["ant(2'')-Ia"]); G['aac3II']=has(['aac(3)-II']); G['aac3other']=has(['aac(3)-I','aac(3)-IV','aac(3)-VI'])&~G.aac3II
G['methylase']=has(['armA','rmt','npm']); G['aph2']=has(["aph(2'')"])
def grp(r):
    if r.methylase: return '16S_methylase'
    tags=[k for k in ['aac6Ib','ant2Ia','aac3II','aac3other','aph2'] if r[k]]
    return '+'.join(tags) if tags else 'none_of_these'
G['group']=G.apply(grp,axis=1)
def logit(p): p=np.clip(p,1e-6,1-1e-6); return np.log(p/(1-p))
def calfit(p,y):
    z=logit(p); Xd=np.c_[np.ones_like(z),z]; b=np.zeros(2)
    for _ in range(50):
        mu=1/(1+np.exp(-Xd@b)); W=mu*(1-mu); H=Xd.T@(Xd*W[:,None]); g=Xd.T@(y-mu); b+=np.linalg.solve(H,g)
    cov=np.linalg.inv(H); return dict(intercept=b[0],slope=b[1],slope_se=float(np.sqrt(cov[1,1])))
def citl(p,y):  # calibration-in-the-large: intercept with slope fixed at 1 (offset logit p)
    z=logit(p); a=0.0
    for _ in range(50):
        mu=1/(1+np.exp(-(a+z))); a+=np.sum(y-mu)/np.sum(mu*(1-mu))
    return a
out={}; rel=[]
ARMS={'M1':'p_m1','a1':'p_a1','b':'p_b'}
for t in [4,8]:
    el=set(E[(E.drug=='tobramycin')&(E.t==t)&E.eligible].cluster)
    s=V[(V.drug=='tobramycin')&(V.t==t)&V.cluster.isin(el)&V.y.notna()]
    o={'clusters':sorted(map(int,el)),'n':len(s),'obs':float(s.y.mean())}
    for a,c in ARMS.items():
        f=calfit(s[c].values,s.y.values); o[a]=dict(mean_p=float(s[c].mean()),cal_slope=f['slope'],slope_se=f['slope_se'],cal_intercept_given_slope=f['intercept'],
             citl_logit=citl(s[c].values,s.y.values),brier=float(((s[c]-s.y)**2).mean()))
        q=pd.qcut(s[c].rank(method='first'),10,labels=False)
        for b_,ss in s.groupby(q):
            rel.append(dict(t=t,arm=a,bin=int(b_),n=len(ss),mean_p=ss[c].mean(),obs=ss.y.mean(),gap=ss[c].mean()-ss.y.mean()))
        r=pd.DataFrame([x for x in rel if x['t']==t and x['arm']==a]); o[a]['ECE_10eqcount']=float((r.n*r.gap.abs()).sum()/r.n.sum())
    out[f'tobramycin_t{t}']=o
pd.DataFrame(rel).to_csv(f'{B}/v8_dev/d2_tob_reliability_eqcount10.csv',index=False)
# mechanism: genotype-stratified predicted vs observed mass at MIC == 4 (tobramycin), pooled over the 7 clusters eligible at both t
el=set(E[(E.drug=='tobramycin')&(E.t==4)&E.eligible].cluster)&set(E[(E.drug=='tobramycin')&(E.t==8)&E.eligible].cluster)
w=V[(V.drug=='tobramycin')&V.cluster.isin(el)].pivot_table(index=['genome_id','cluster','lo','hi','sigma','family','T'],columns='t',values=['p_m1','p_a1','p_b','y']).reset_index()
w.columns=['_'.join(map(str,c)).strip('_') for c in w.columns]
w['group']=G.group.reindex(w.genome_id).values
dec=w.y_4.notna()&w.y_8.notna()
w['obs_mass4']=np.where(dec,(w.y_4-w.y_8),np.nan)
rows=[]
for g_,ss in w.groupby('group'):
    d=ss[ss.y_4.notna()&ss.y_8.notna()]
    rows.append(dict(group=g_,n=len(ss),n_dec_both=len(d),obs_ge4=d.y_4.mean(),obs_ge8=d.y_8.mean(),obs_mass_at_4=d.obs_mass4.mean(),
        m1_p4=d.p_m1_4.mean(),m1_p8=d.p_m1_8.mean(),m1_mass_at_4=(d.p_m1_4-d.p_m1_8).mean(),
        a1_p4=d.p_a1_4.mean(),a1_p8=d.p_a1_8.mean(),b_p4=d.p_b_4.mean(),b_p8=d.p_b_8.mean(),
        brier_m1_t4=((d.p_m1_4-d.y_4)**2).mean(),brier_a1_t4=((d.p_a1_4-d.y_4)**2).mean(),
        brier_m1_t8=((d.p_m1_8-d.y_8)**2).mean(),brier_a1_t8=((d.p_a1_8-d.y_8)**2).mean(),
        exact_k_counts=ss.assign(kk=np.where(np.isfinite(ss.lo)&np.isfinite(ss.hi),ss.hi.astype(str),np.where(np.isfinite(ss.hi),'<='+ss.hi.astype(str),'>'+ss.lo.astype(str)))).kk.value_counts().to_dict()))
GT=pd.DataFrame(rows).sort_values('n',ascending=False); GT.to_csv(f'{B}/v8_dev/d2_tob_genotype_mass_at_4.csv',index=False)
tot=w[dec]; out['tob_mass_at_4_pooled']=dict(n=int(dec.sum()),obs=float(tot.obs_mass4.mean()),m1=float((tot.p_m1_4-tot.p_m1_8).mean()),a1=float((tot.p_a1_4-tot.p_a1_8).mean()),b=float((tot.p_b_4-tot.p_b_8).mean()),
   a1_noncoherent_frac=float((tot.p_a1_8>tot.p_a1_4).mean()))
# Brier gap decomposition by genotype group (share of pooled M1-a1 gap at t=4)
gap=((tot.p_m1_4-tot.y_4)**2-(tot.p_a1_4-tot.y_4)**2); out['tob_t4_gap_share_by_group']=(gap.groupby(tot.group).sum()/len(tot)).sort_values().to_dict()
gap8=((tot.p_m1_8-tot.y_8)**2-(tot.p_a1_8-tot.y_8)**2); out['tob_t8_gap_share_by_group']=(gap8.groupby(tot.group).sum()/len(tot)).sort_values().to_dict()
# cluster 12 amikacin t=16
s=V[(V.drug=='amikacin')&(V.t==16)&(V.cluster==12)&V.y.notna()].copy(); s['group']=G.group.reindex(s.genome_id).values
o={'n':len(s),'obs':float(s.y.mean()),'sigma':float(s.sigma.iloc[0]),'family':s.family.iloc[0]}
for a,c in ARMS.items():
    o[a]=dict(mean=float(s[c].mean()),quantiles={q:float(s[c].quantile(q)) for q in [0.05,0.1,0.25,0.5,0.75,0.9,0.95]},
              mean_given_y1=float(s[s.y==1][c].mean()),mean_given_y0=float(s[s.y==0][c].mean()),frac_ge_0_5=float((s[c]>=0.5).mean()),
              hist_0_1_by_0_1=np.histogram(s[c],bins=np.linspace(0,1,11))[0].tolist())
o['M1_T_quantiles_log2']={q:float(s['T'].quantile(q)) for q in [0.1,0.25,0.5,0.75,0.9]}; o['threshold_c_log2']=3.0
o['corr_pm1_pa1']=float(np.corrcoef(s.p_m1,s.p_a1)[0,1]); o['frac_pm1_lt_pa1']=float((s.p_m1<s.p_a1).mean())
gr=[]
for g_,ss in s.groupby('group'):
    gr.append(dict(group=g_,n=len(ss),obs=ss.y.mean(),m1=ss.p_m1.mean(),a1=ss.p_a1.mean(),b=ss.p_b.mean(),m1_T_median=ss['T'].median(),
        reported=ss.assign(kk=np.where(np.isfinite(ss.lo)&np.isfinite(ss.hi),(2.0**ss.hi).astype(str),np.where(np.isfinite(ss.hi),'<='+(2**ss.hi).astype(str),'>'+(2**ss.lo).astype(str)))).kk.value_counts().to_dict()))
C12=pd.DataFrame(gr).sort_values('n',ascending=False); C12.to_csv(f'{B}/v8_dev/d2_c12_amk_by_genotype.csv',index=False)
o['gap_m1_minus_a1_by_group_contrib']=((s.p_m1-s.p_a1).groupby(s.group).sum()/len(s)).to_dict()
out['cluster12_amikacin_t16']=o
json.dump(out,open(f'{B}/v8_dev/d2_summary.json','w'),indent=1,default=float)
print(json.dumps(out,indent=1,default=float)); print(GT.drop(columns='exact_k_counts').round(3).to_string()); print(C12.round(3).to_string())
