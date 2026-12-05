# Variant 10 (Addendum D): per-genome few-label lineage adaptation design check. Exploratory.
import pandas as pd, numpy as np
W=pd.read_csv('results_round2/heldout_vector_level_v8.csv',dtype={'genome_id':str})
E=pd.read_csv('../loco/eligibility_table.csv'); E=E[(E.role=='primary')&E.eligible]
VEC={'gentamicin':[4,8],'tobramycin':[4,8],'amikacin':[16]}; ARM=['cs-sel','a','a1']; PR=[8,10,11,12,15]; DR=list(VEC)
def lg(p): p=np.clip(p,1e-4,1-1e-4); return np.log(p/(1-p))
def fit_delta(z,y):
    d=0.0
    for _ in range(40):
        q=1/(1+np.exp(-(z+d))); d+=(np.sum(y-q)-d)/(np.sum(q*(1-q))+1)
    return d
rows=[]
for d,ts in VEC.items():
    for g in sorted(W.cluster.unique()):
        S=W[(W.drug==d)&(W.cluster==g)&W.t.isin(ts)]
        if S.empty: continue
        P={x:S.pivot_table(index='genome_id',columns='t',values='p_'+x) for x in ARM}; Y=S.pivot_table(index='genome_id',columns='t',values='y',dropna=False).reindex(P['a'].index)
        gids=np.array(sorted(P['a'].index)); unc=(P['cs-sel'].reindex(gids)-0.5).abs().mean(axis=1).values
        Uorder=gids[np.lexsort((gids,unc))]
        for k in [5,10,20]:
            if len(gids)<=k+5: continue
            draws=[('U',0,set(Uorder[:k]))]+[('R',s,set(np.random.default_rng(10007*s+31*g+k).choice(gids,k,replace=False))) for s in range(200)]
            for rule,seed,sel in draws:
                sm=np.isin(gids,list(sel)); r=dict(drug=d,cluster=int(g),k=k,rule=rule,seed=seed)
                adapted={}
                for x in ARM:
                    pa=pd.DataFrame(index=gids)
                    for t in ts:
                        p=P[x].reindex(gids)[t].values; y=Y.reindex(gids)[t].values; ok=sm&~np.isnan(y)
                        dl=fit_delta(lg(p[ok]),y[ok]) if ok.any() else 0.0; pa[t]=1/(1+np.exp(-(lg(p)+dl)))
                    if len(ts)==2: hi=pa.max(axis=1); lo=pa.min(axis=1); pa[ts[0]]=hi; pa[ts[1]]=lo
                    adapted[x]=pa
                for t in ts:
                    el=((E.drug==d)&(E.t==t)&(E.cluster==g)).any()
                    y=Y.reindex(gids)[t].values; rest=~sm&~np.isnan(y); ks=sm&~np.isnan(y)
                    if rest.sum()==0: continue
                    rr=dict(r,t=t,eligible=el,n_rest=int(rest.sum()),n_klab=int(ks.sum()))
                    for x in ARM:
                        p0=P[x].reindex(gids)[t].values; rr['BS0_'+x]=np.mean((p0[rest]-y[rest])**2); rr['BSk_'+x]=np.mean((adapted[x][t].values[rest]-y[rest])**2)
                    c=(y[ks].sum()+0.5)/(ks.sum()+1); rr['BS_prev']=np.mean((c-y[rest])**2)
                    rows.append(rr)
R=pd.DataFrame(rows); R.to_csv('results_round2/fewlabel_v10.csv',index=False)
cols=[f'BS0_{x}' for x in ARM]+[f'BSk_{x}' for x in ARM]+['BS_prev']
def agg(df,clusters,elig_only=True):
    df=df[df.eligible] if elig_only else df
    m=df.groupby(['drug','t','cluster'])[cols].mean().reset_index()
    out={}
    for c in cols:
        per=[np.mean([m[(m.cluster==g)&(m.drug==dd)][c].mean() for dd in DR if ((m.cluster==g)&(m.drug==dd)).any()]) for g in clusters]
        out[c]=round(float(np.mean(per)),4)
    return out
for k in [5,10,20]:
    for rule in ['R','U']:
        x=R[(R.k==k)&(R.rule==rule)]
        prim=agg(x[x.cluster.isin(PR)],PR); allc=agg(x,sorted(x[x.eligible].cluster.unique()))
        c12=x[(x.cluster==12)&(x.drug=='amikacin')][cols].mean().round(4).to_dict()
        print(f'k={k} rule={rule} PRIMARY {prim}'); print(f'        ALL-ELIG {allc}'); print(f'        C12-AMK16 {c12}')
        pc=x[x.cluster.isin(PR)&x.eligible].groupby(['cluster','drug','t'])[cols].mean().reset_index().groupby('cluster')[cols].mean()
        print('        per-cluster (a unadapted - cs-sel adapted):',(pc.BS0_a-pc['BSk_cs-sel']).round(4).to_dict(),'| prev-control minus cs-sel adapted:',(pc.BS_prev-pc['BSk_cs-sel']).round(4).to_dict())
