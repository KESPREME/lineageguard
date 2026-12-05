# v8_dev D2b: TRAINING-side (clusters != 12) amikacin MIC distribution by genotype group, to explain M1's extra downward pull on held-out cluster 12.
# Uses only training-fold labels for fold 12 (which v7 M1/a1 also used) plus the already-seen held-out summary from D2.
import pandas as pd, numpy as np, json, importlib.util, sys
B='/workspace/lineageguard/al_redesign/v7'
spec=importlib.util.spec_from_file_location('d2',f'{B}/v8_dev/d2_calibration_mechanism.py')
X=pd.read_csv(f'{B}/loco/data/X_eval2259.csv.gz',index_col=0,dtype={0:str}); X.index=X.index.astype(str)
L=pd.read_csv(f'{B}/loco/data/mic_intervals_eval2259.csv',dtype={'genome_id':str}); C=pd.read_csv(f'{B}/loco/data/clusters.csv',dtype={'genome_id':str}).set_index('genome_id').cluster
a=L[(L.drug=='amikacin')].copy(); a['cluster']=C.reindex(a.genome_id).values; a=a[a.cluster!=12]
aac=[k for k in X.columns if k.startswith("aac(6')-Ib")]; a['aac6Ib']=(X.loc[a.genome_id,aac].sum(axis=1)>0).values
def lab(r):
    if np.isfinite(r.lo) and np.isfinite(r.hi): return str(2.0**r.hi)
    if np.isfinite(r.hi): return '<='+str(2.0**r.hi)
    return '>'+str(2.0**r.lo)
a['rep']=a.apply(lab,axis=1); c=3.0
a['state16']=np.where(a.lo>=c,'R',np.where(a.hi<=c,'S','straddle'))
out={}
for g,s in a.groupby('aac6Ib'):
    out[f'aac6Ib={g}']=dict(n=len(s),state_at_16=s.state16.value_counts().to_dict(),P_R_among_decidable=float((s.state16=='R').sum()/(s.state16!='straddle').sum()),
                           reported=s.rep.value_counts().head(12).to_dict(),by_cluster_P_R={int(k):round(float((v.state16=='R').sum()/max(1,(v.state16!='straddle').sum())),3) for k,v in s.groupby('cluster')})
json.dump(out,open(f'{B}/v8_dev/d2b_c12_training_side.json','w'),indent=1); print(json.dumps(out,indent=1))
