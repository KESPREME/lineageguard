# PLAN v7.0 §7 dev-only sanity check. dev genomes only (777 exact matches). No cluster scored, no LOCO.
# Arms: M1 (LightGBM + locked interval-censored objective v7/aft_lgb/aft_obj.py), a1 (LightGBM binary per vector), (b) (LightGBM L2, descriptive).
import os, sys, json, math, time, hashlib
import numpy as np, pandas as pd, lightgbm as lgb
from multiprocessing import Pool
from scipy.optimize import minimize, minimize_scalar
from scipy.stats import norm, logistic
from sklearn.model_selection import GroupKFold
from sklearn.metrics import roc_auc_score
BASE = '/workspace/lineageguard/al_redesign'; os.chdir(BASE)
sys.path.insert(0, BASE + '/v7/aft_lgb')
assert hashlib.sha256(open('v7/aft_lgb/aft_obj.py', 'rb').read()).hexdigest() == '1e84eacba5543f41587d2ceb5992f7d881933fbeb43c52011c2fe670e3f8ee9b'
from aft_obj import nll_gh
OUT = 'v7/dev_sanity/results'; os.makedirs(OUT, exist_ok=True)
DATA = 'v7/dev_sanity/data'
X = pd.read_csv(f'{DATA}/X_dev777.csv.gz', index_col=0, dtype={0: str}); X.index = X.index.astype(str)
ST = pd.read_csv(f'{DATA}/st_dev777.csv', dtype=str).set_index('genome_id').st.reindex(X.index)
LAB = pd.read_csv(f'{DATA}/mic_intervals_dev777.csv', dtype={'genome_id': str})
assert len(X) == 777 and ST.notna().all() and set(LAB.genome_id) <= set(X.index)
XA = X.values.astype(np.float32); GID = np.array(X.index); POS = {g: i for i, g in enumerate(GID)}
DRUGS = ['gentamicin', 'tobramycin', 'amikacin']
VECTORS = [('gentamicin', 4), ('gentamicin', 8), ('tobramycin', 4), ('tobramycin', 8), ('amikacin', 16)]
DEPTHS = [3, 5]; SIGMAS = [0.5, 0.75, 1.0, 1.5, 2.0]; FAMS = ['normal', 'logistic']; CAP = 500; LR = 0.05
SEEDS = [11, 23, 37, 53, 71]; TUNE_SEED = SEEDS[0]
def params(depth, seed, **kw):
    p = dict(learning_rate=LR, max_depth=depth, num_leaves=min(15, 2 ** depth), min_child_samples=5, min_sum_hessian_in_leaf=0.5,
             colsample_bytree=0.5, reg_lambda=5.0, num_threads=1, verbose=-1, seed=seed, deterministic=True, force_col_wise=True)
    p.update(kw); return p
# ---- splits (label-free: ST only) ----
OUTER = np.empty(len(GID), int)
for k, (_, te) in enumerate(GroupKFold(5).split(XA, groups=ST.values)): OUTER[te] = k
INNER = {}
for k in range(5):
    tr = np.where(OUTER != k)[0]; a = np.full(len(GID), -1)
    for j, (_, te) in enumerate(GroupKFold(4).split(tr, groups=ST.values[tr])): a[tr[te]] = j
    INNER[k] = a
assert all(len(set(ST.values[OUTER == k]) & set(ST.values[OUTER != k])) == 0 for k in range(5))
def drug_rows(drug):
    d = LAB[LAB.drug == drug]; idx = np.array([POS[g] for g in d.genome_id])
    return idx, d.lo.values.astype(float), d.hi.values.astype(float)
DR = {d: drug_rows(d) for d in DRUGS}
def dec_label(lo, hi, t):
    c = math.log2(t) - 1   # positive: reported >= t  <=> Y > log2 t - 1
    y = np.full(len(lo), np.nan); y[lo >= c] = 1; y[hi <= c] = 0; return y
def subst(lo, hi):   # (b) grid-aligned: exact k->k, <=c->c, <c->c/2, >=c->c, >c->2c  ==  hi if finite else lo+1
    return np.where(np.isfinite(hi), hi, lo + 1)
def init_loc(lo, hi, sigma, fam):
    fin = np.r_[lo[np.isfinite(lo)], hi[np.isfinite(hi)]]
    r = minimize_scalar(lambda T: nll_gh(np.full(len(lo), T), lo, hi, sigma, fam)[0].sum(), bounds=(fin.min() - 5, fin.max() + 5), method='bounded', options=dict(xatol=1e-7))
    return float(r.x)
def null_fit(lo, hi, fam):
    T0 = init_loc(lo, hi, 1.0, fam)
    r = minimize(lambda p: nll_gh(np.full(len(lo), p[0]), lo, hi, math.exp(p[1]), fam)[0].sum(), [T0, 0.0], method='Nelder-Mead', options=dict(xatol=1e-8, fatol=1e-10, maxiter=5000))
    return float(r.x[0]), float(math.exp(r.x[1]))
def fit_m1(Xtr, lo, hi, depth, sigma, fam, seed, rounds, Xva=None, lova=None, hiva=None):
    T0 = init_loc(lo, hi, sigma, fam)
    def fobj(p, d): _, g, h = nll_gh(p, lo, hi, sigma, fam); return g, h
    dtr = lgb.Dataset(Xtr, init_score=np.full(len(lo), T0), free_raw_data=False)
    hist = []; kw = {}
    if Xva is not None:
        dva = lgb.Dataset(Xva, init_score=np.full(len(lova), T0), reference=dtr)
        def fe(p, d): v = float(nll_gh(p, lova, hiva, sigma, fam)[0].mean()); hist.append(v); return 'inll', v, False
        kw = dict(valid_sets=[dva], feval=fe)
    b = lgb.train(params(depth, seed, objective=fobj, metric='None'), dtr, rounds, **kw)
    return b, T0, np.array(hist)
# ---- inner-CV jobs ----
def job_m1(a):
    drug, k, j, depth, fam, sigma = a; idx, lo, hi = DR[drug]; inn = INNER[k][idx]
    tr = (OUTER[idx] != k) & (inn != j) & (inn >= 0); va = (OUTER[idx] != k) & (inn == j)
    _, _, h = fit_m1(XA[idx[tr]], lo[tr], hi[tr], depth, sigma, fam, TUNE_SEED, CAP, XA[idx[va]], lo[va], hi[va])
    return a, h, int(va.sum())
def job_a1(a):
    drug, t, k, j, depth = a; idx, lo, hi = DR[drug]; y = dec_label(lo, hi, t); ok = ~np.isnan(y); idx, y = idx[ok], y[ok]; inn = INNER[k][idx]
    tr = (OUTER[idx] != k) & (inn != j) & (inn >= 0); va = (OUTER[idx] != k) & (inn == j)
    hist = {}
    dtr = lgb.Dataset(XA[idx[tr]], y[tr]); dva = lgb.Dataset(XA[idx[va]], y[va], reference=dtr)
    lgb.train(params(depth, TUNE_SEED, objective='binary', metric='binary_logloss'), dtr, CAP, valid_sets=[dva], callbacks=[lgb.record_evaluation(hist)])
    return a, np.array(hist['valid_0']['binary_logloss']), int(va.sum())
def job_b(a):
    drug, k, j, depth = a; idx, lo, hi = DR[drug]; v = subst(lo, hi); inn = INNER[k][idx]
    tr = (OUTER[idx] != k) & (inn != j) & (inn >= 0); va = (OUTER[idx] != k) & (inn == j)
    preds = []
    def fe(p, d): preds.append(p.copy()); return 'l2x', float(np.mean((p - d.get_label()) ** 2)), False
    dtr = lgb.Dataset(XA[idx[tr]], v[tr]); dva = lgb.Dataset(XA[idx[va]], v[va], reference=dtr)
    lgb.train(params(depth, TUNE_SEED, objective='regression', metric='None'), dtr, CAP, valid_sets=[dva], feval=fe)
    P = np.array(preds)          # (rounds, n_va)
    return a, ((P - v[va]) ** 2).mean(1), P, v[va], int(va.sum())
# ---- final fits on outer training fold, predict outer held-out ----
def job_final_m1(a):
    drug, k, depth, fam, sigma, rounds = a; idx, lo, hi = DR[drug]; tr = OUTER[idx] != k; te = ~tr
    Ts = []
    for s in SEEDS:
        b, T0, _ = fit_m1(XA[idx[tr]], lo[tr], hi[tr], depth, sigma, fam, s, rounds)
        Ts.append(b.predict(XA[idx[te]], raw_score=True) + T0)
    return a, np.array(Ts)
def job_final_a1(a):
    drug, t, k, depth, rounds = a; idx, lo, hi = DR[drug]; y = dec_label(lo, hi, t); ok = ~np.isnan(y); tr = ok & (OUTER[idx] != k)
    te = OUTER[idx] == k   # predict every held-out row with an MIC; metrics later on decidable rows
    M = []
    for s in SEEDS:
        b = lgb.train(params(depth, s, objective='binary', metric='None'), lgb.Dataset(XA[idx[tr]], y[tr]), rounds)
        M.append(b.predict(XA[idx[te]], raw_score=True))
    return a, np.array(M)
def job_final_b(a):
    drug, k, depth, rounds = a; idx, lo, hi = DR[drug]; v = subst(lo, hi); tr = OUTER[idx] != k; te = ~tr
    P = []
    for s in SEEDS:
        b = lgb.train(params(depth, s, objective='regression', metric='None'), lgb.Dataset(XA[idx[tr]], v[tr]), rounds)
        P.append(b.predict(XA[idx[te]]))
    return a, np.array(P)
def F_sf(z, fam): return norm.sf(z) if fam == 'normal' else logistic.sf(z)
def calib(p, y):
    z = np.log(np.clip(p, 1e-6, 1 - 1e-6) / (1 - np.clip(p, 1e-6, 1 - 1e-6))); A = np.c_[np.ones_like(z), z]; th = np.zeros(2)
    for _ in range(100):
        q = 1 / (1 + np.exp(-A @ th)); W = q * (1 - q); H = A.T @ (A * W[:, None]); th = th + np.linalg.solve(H, A.T @ (y - q))
    q = 1 / (1 + np.exp(-A @ th)); cov = np.linalg.inv(A.T @ (A * (q * (1 - q))[:, None])); se = np.sqrt(np.diag(cov))
    return dict(intercept=float(th[0]), slope=float(th[1]), slope_ci95=[float(th[1] - 1.96 * se[1]), float(th[1] + 1.96 * se[1])], n=int(len(y)), n_pos=int(y.sum()))
if __name__ == '__main__':
    t0 = time.time(); log = open(f'{OUT}/run.log', 'a')
    def say(*s):
        msg = time.strftime('%H:%M:%S') + ' ' + ' '.join(map(str, s)); print(msg, flush=True); log.write(msg + '\n'); log.flush()
    say('start; outer fold sizes', np.bincount(OUTER).tolist())
    jm1 = [(d, k, j, dp, f, s) for d in DRUGS for k in range(5) for j in range(4) for dp in DEPTHS for f in FAMS for s in SIGMAS]
    ja1 = [(d, t, k, j, dp) for d, t in VECTORS for k in range(5) for j in range(4) for dp in DEPTHS]
    jb = [(d, k, j, dp) for d in DRUGS for k in range(5) for j in range(4) for dp in DEPTHS]
    with Pool(7) as pool:
        rb = pool.map(job_b, jb); say('b inner done')
        ra1 = pool.map(job_a1, ja1); say('a1 inner done')
        rm1 = pool.map(job_m1, jm1, chunksize=4); say('M1 inner done')
        # selection: per (arm, drug/vector, outer fold): argmin over config and rounds of the mean inner validation loss
        sel = {'M1': {}, 'a1': {}, 'b': {}}
        for d in DRUGS:
            for k in range(5):
                best = None
                for dp in DEPTHS:
                    for f in FAMS:
                        for s in SIGMAS:
                            H = np.vstack([h for a, h, n in rm1 if a[0] == d and a[1] == k and a[3] == dp and a[4] == f and a[5] == s]).mean(0)
                            r = int(np.argmin(H)); c = (float(H[r]), dp, f, s, r + 1)
                            if best is None or c[0] < best[0]: best = c
                sel['M1'][(d, k)] = dict(loss=best[0], depth=best[1], family=best[2], sigma=best[3], rounds=best[4])
                bb = None
                for dp in DEPTHS:
                    H = np.vstack([h for a, h, P, v, n in rb if a[0] == d and a[1] == k and a[3] == dp]).mean(0); r = int(np.argmin(H))
                    if bb is None or H[r] < bb[0]: bb = (float(H[r]), dp, r + 1)
                res = np.concatenate([P[bb[2] - 1] - v for a, h, P, v, n in rb if a[0] == d and a[1] == k and a[3] == bb[1]])
                sel['b'][(d, k)] = dict(loss=bb[0], depth=bb[1], rounds=bb[2], sigma_b=float(res.std()), n_inner_oof=int(len(res)))
        for d, t in VECTORS:
            for k in range(5):
                ba = None
                for dp in DEPTHS:
                    H = np.vstack([h for a, h, n in ra1 if a[0] == d and a[1] == t and a[2] == k and a[4] == dp]).mean(0); r = int(np.argmin(H))
                    if ba is None or H[r] < ba[0]: ba = (float(H[r]), dp, r + 1)
                sel['a1'][(d, t, k)] = dict(loss=ba[0], depth=ba[1], rounds=ba[2])
        say('selection done')
        fm1 = pool.map(job_final_m1, [(d, k, v['depth'], v['family'], v['sigma'], v['rounds']) for (d, k), v in sel['M1'].items()])
        fa1 = pool.map(job_final_a1, [(d, t, k, v['depth'], v['rounds']) for (d, t, k), v in sel['a1'].items()])
        fb = pool.map(job_final_b, [(d, k, v['depth'], v['rounds']) for (d, k), v in sel['b'].items()])
        say('final fits done')
    # ---- assemble out-of-fold predictions ----
    rows = []
    for (a, Ts) in fm1:
        d, k = a[0], a[1]; idx, lo, hi = DR[d]; te = OUTER[idx] == k
        T = Ts.mean(0); sm = sel['M1'][(d, k)]; sb = sel['b'][(d, k)]
        Pb = [P for (aa, P) in fb if aa[0] == d and aa[1] == k][0].mean(0)
        tr = ~te; mu0, s0 = null_fit(lo[tr], hi[tr], sm['family'])
        ll_m1 = -nll_gh(T, lo[te], hi[te], sm['sigma'], sm['family'])[0]
        ll_null = -nll_gh(np.full(te.sum(), mu0), lo[te], hi[te], s0, sm['family'])[0]
        mu0f = init_loc(lo[tr], hi[tr], sm['sigma'], sm['family'])
        ll_null_fixsig = -nll_gh(np.full(te.sum(), mu0f), lo[te], hi[te], sm['sigma'], sm['family'])[0]
        sbs = sb['sigma_b'] * (math.sqrt(3) / math.pi if sm['family'] == 'logistic' else 1.0)
        for i, g in enumerate(idx[te]):
            rows.append(dict(genome_id=GID[g], drug=d, fold=k, lo=lo[te][i], hi=hi[te][i], T=T[i], T_seed_sd=Ts[:, i].std(), sigma=sm['sigma'], family=sm['family'],
                             ll_m1=ll_m1[i], ll_null=ll_null[i], ll_null_fixsig=ll_null_fixsig[i], null_mu=mu0, null_s=s0, yhat_b=Pb[i], s_b=sbs))
    O = pd.DataFrame(rows)
    vrows = []
    for d, t in VECTORS:
        sub = O[O.drug == d].copy(); y = dec_label(sub.lo.values, sub.hi.values, t); c = math.log2(t) - 1
        sub['t'] = t; sub['y'] = y
        sub['p_m1'] = F_sf((c - sub['T'].values) / sub.sigma.values, sub.family.values[0]) if sub.family.nunique() == 1 else [F_sf((c - T_) / s_, f_) for T_, s_, f_ in zip(sub['T'], sub.sigma, sub.family)]
        sub['p_b'] = [F_sf((math.log2(t) - 0.5 - yb) / sb_, f_) for yb, sb_, f_ in zip(sub.yhat_b, sub.s_b, sub.family)]
        marg = {}
        for (aa, M) in fa1:
            if aa[0] == d and aa[1] == t:
                idx, lo, hi = DR[d]; te = OUTER[idx] == aa[2]
                for g, mm in zip(idx[te], M.mean(0)): marg[GID[g]] = mm
        sub['m_a1'] = sub.genome_id.map(marg); sub['p_a1'] = 1 / (1 + np.exp(-sub.m_a1))
        vrows.append(sub)
    V = pd.concat(vrows); O.to_csv(f'{OUT}/oof_drug_level.csv', index=False); V.to_csv(f'{OUT}/oof_vector_level.csv', index=False)
    json.dump({arm: {str(k): v for k, v in dd.items()} for arm, dd in sel.items()}, open(f'{OUT}/selection.json', 'w'), indent=1)
    say('done', round(time.time() - t0), 's')
