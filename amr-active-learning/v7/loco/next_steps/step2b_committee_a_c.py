# Step 2b (pre-specified secondaries, descriptive; DEVIATIONS D5.6): committee (a) on MIC-derived decidable labels per vector, and reference (c) = v6 committee on recorded SIR labels.
# (c) label column: `SIR` of data/mendeley_kp/train_test_split_{drug}.tsv, read with usecols=['genome_id','SIR'] (the `split` column, which holds clade_k, is never loaded).
import os
for k in ['OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS']: os.environ[k] = '1'
import sys, json, math, time, hashlib, resource
import numpy as np, pandas as pd
from multiprocessing import Pool
BASE = '/workspace/lineageguard/al_redesign'; sys.path.insert(0, BASE + '/lgal')
from lgal.committee import Committee, target_weights
from lgal.config import DEFAULT
import lightgbm as lgb
from sklearn.linear_model import LogisticRegression
PLAN = f'{BASE}/v7/PLAN_v7.0_DRAFT_r6_decisions.md'
assert hashlib.sha256(open(PLAN, 'rb').read()).hexdigest() == 'dadd26ef7739ed0c1d9d0f25ecace786908881b3f6810699c153bce6d18213be'
D = f'{BASE}/v7/loco/data'; OUT = f'{BASE}/v7/loco/next_steps'
X = pd.read_csv(f'{D}/X_eval2259.csv.gz', index_col=0, dtype={0: str}); X.index = X.index.astype(str)
CL = pd.read_csv(f'{D}/clusters.csv', dtype={'genome_id': str}).set_index('genome_id').cluster.reindex(X.index).values.astype(int)
XA = X.values.astype(np.float32); GID = np.array(X.index); POS = {g: i for i, g in enumerate(GID)}
LAB = pd.read_csv(f'{D}/mic_intervals_eval2259.csv', dtype={'genome_id': str})
dev = set(pd.read_csv(f'{BASE}/v7/dev_sanity/data/st_dev777.csv', dtype=str).genome_id); assert not (dev & set(GID))
SIR = {}
for d in ['gentamicin', 'tobramycin', 'amikacin']:
    s = pd.read_csv(f'{BASE}/data/mendeley_kp/train_test_split_{d}.tsv', sep='\t', dtype=str, usecols=['genome_id', 'SIR'])
    assert list(s.columns) == ['genome_id', 'SIR']
    s = s.dropna(subset=['genome_id']); s = s[s.genome_id.isin(POS)]
    s = s[s.SIR.isin(['R', 'S'])].drop_duplicates()
    conf = s.genome_id[s.genome_id.duplicated()]; s = s[~s.genome_id.isin(set(conf))]
    SIR[d] = s.set_index('genome_id').SIR.map({'R': 1, 'S': 0})
SEEDS = [11, 23, 37, 53, 71]
class SeqCommittee(Committee):
    """Same as lgal Committee.fit with is_target all False, members fitted sequentially (1 thread); member seeds identical."""
    def fit(self, X, y):
        is_target = np.zeros(len(y), bool); w = target_weights(int(len(y)), is_target, self.cfg)
        pos = np.where(y == 1)[0]; neg = np.where(y == 0)[0]; src = np.arange(len(y))
        self.lgbms = []
        for mbr in range(self.cfg.n_lgbm):
            r = np.random.default_rng(self.seed * 1000 + mbr)
            boot = [r.choice(grp, size=len(grp), replace=True) for grp in [np.intersect1d(src, pos), np.intersect1d(src, neg)] if len(grp)]
            bi = np.concatenate(boot)
            clf = lgb.LGBMClassifier(**self._lgb_params(), random_state=self.seed * 1000 + mbr); clf.fit(X[bi], y[bi], sample_weight=w[bi]); self.lgbms.append(clf)
        self.logit = LogisticRegression(penalty='l2', C=1.0, max_iter=500, solver='liblinear')
        try: self.logit.fit(X, y, sample_weight=w)
        except Exception: self.logit = None
        return self
def dec_label(lo, hi, t):
    c = math.log2(t) - 1; y = np.full(len(lo), np.nan); y[lo >= c] = 1; y[hi <= c] = 0; return y
def job(a):
    arm, d, t, g = a
    if arm == 'a':
        L = LAB[LAB.drug == d]; idx = np.array([POS[x] for x in L.genome_id]); y = dec_label(L.lo.values, L.hi.values, t)
        tr = (CL[idx] != g) & ~np.isnan(y); tri = idx[tr]; ytr = y[tr].astype(int)
    else:
        s = SIR[d]; tri = np.array([POS[x] for x in s.index]); ytr = s.values.astype(int); m = CL[tri] != g; tri, ytr = tri[m], ytr[m]
    te = np.where(CL == g)[0]
    P = np.mean([SeqCommittee(DEFAULT, sd).fit(XA[tri], ytr).pbar(XA[te]) for sd in SEEDS], axis=0)
    return dict(arm=arm, drug=d, t=t, cluster=g, n_train=len(tri), pos_train=int(ytr.sum()), gid=GID[te].tolist(), p=P.tolist(), rss_mb=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024)
if __name__ == '__main__':
    t0 = time.time()
    VA = [('gentamicin', 4), ('gentamicin', 8), ('tobramycin', 4), ('tobramycin', 8), ('amikacin', 16), ('gentamicin', 16), ('tobramycin', 16), ('amikacin', 64)]
    jobs = [('a', d, t, g) for d, t in VA for g in sorted(set(CL))] + [('c', d, 0, g) for d in ['gentamicin', 'tobramycin', 'amikacin'] for g in sorted(set(CL))]
    with Pool(6) as pool: R = pool.map(job, jobs, chunksize=1)
    rows = []
    for r in R:
        for gid, p in zip(r['gid'], r['p']): rows.append((r['arm'], r['drug'], r['t'], r['cluster'], gid, p))
    pd.DataFrame(rows, columns=['arm', 'drug', 't', 'cluster', 'genome_id', 'p']).to_csv(f'{OUT}/committee_heldout_predictions.csv', index=False)
    meta = [dict({k: v for k, v in r.items() if k not in ('gid', 'p')}) for r in R]
    json.dump(dict(jobs=meta, sir_counts={d: dict(n=int(len(s)), R=int(s.sum())) for d, s in SIR.items()}, seconds=time.time() - t0,
                   peak_worker_rss_mb=max(m['rss_mb'] for m in meta), main_rss_mb=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024), open(f'{OUT}/committee_run_meta.json', 'w'), indent=1, default=float)
    print('done', time.time() - t0, max(m['rss_mb'] for m in meta))
