# Compute-timing pilot ONLY. Labels are SYNTHETIC (random), never the real phenotypes,
# so no AL performance information is generated (avoids peeking before pre-registration).
import gzip,time,numpy as np,scipy.sparse as sp,pandas as pd
t0=time.time()
f=gzip.open('../data/mendeley_ecoli/gene_presence_absence.Rtab.gz','rt')
hdr=f.readline().rstrip('\n').split('\t'); samples=hdr[1:]; n=len(samples)
rows=[];cols=[];g=0;names=[]
for line in f:
    p=line.rstrip('\n').split('\t'); v=np.frombuffer(''.join(p[1:]).encode(),dtype=np.uint8)-48
    k=v.sum()
    if 0.01*n<=k<=0.99*n:
        idx=np.nonzero(v)[0]; rows.append(idx); cols.append(np.full(len(idx),g)); g+=1; names.append(p[0])
X=sp.csr_matrix((np.ones(sum(len(r) for r in rows),dtype=np.float32),(np.concatenate(rows),np.concatenate(cols))),shape=(n,g))
print('load s',round(time.time()-t0,1),'samples',n,'genes kept (1-99%)',g)
split=pd.read_csv('../data/AMR_prediction/clade_split/extend_E_coli/train_test_split_ciprofloxacin.tsv',sep='\t',dtype=str)
pos={s:i for i,s in enumerate(samples)}; ids=[pos[s] for s in split.genome_id if s in pos]
print('cipro genomes found in Rtab',len(ids),'of',len(split))
rng=np.random.default_rng(0); Xs=X[ids]; y=rng.integers(0,2,len(ids))  # synthetic labels
import lightgbm as lgb
from sklearn.linear_model import LogisticRegression
from sklearn.feature_selection import chi2
t=time.time(); c,_=chi2(Xs,y); top=np.argsort(-np.nan_to_num(c))[:5000]; print('chi2 s',round(time.time()-t,2))
Xt=Xs[:,top].tocsr()
for nr in (200,500):
    t=time.time(); m=lgb.LGBMClassifier(n_estimators=nr,learning_rate=0.05,num_leaves=31,verbose=-1,n_jobs=1).fit(Xt,y); print('lgbm',nr,'rounds 1 core s',round(time.time()-t,2))
t=time.time(); LogisticRegression(penalty='l2',C=0.1,solver='liblinear',max_iter=200).fit(Xt,y); print('L2-logit s',round(time.time()-t,2))
t=time.time(); LogisticRegression(penalty='elasticnet',l1_ratio=0.5,C=0.1,solver='saga',max_iter=200).fit(Xt,y); print('EN-logit saga s',round(time.time()-t,2))
from sklearn.ensemble import RandomForestClassifier
t=time.time(); RandomForestClassifier(n_estimators=300,max_features='sqrt',n_jobs=1,random_state=0).fit(Xt,y); print('RF300 1 core s',round(time.time()-t,2))
