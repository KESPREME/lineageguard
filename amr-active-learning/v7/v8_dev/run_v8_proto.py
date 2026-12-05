# v8 EXPLORATORY prototype (PROTOTYPE_PRESPEC.md). 2,259 LOCO genomes only; same features, inner folds and LightGBM settings as v7 LOCO.
import os, sys, json, math, time, hashlib
import numpy as np, pandas as pd, lightgbm as lgb
from multiprocessing import Pool
BASE = '/workspace/lineageguard/al_redesign'; os.chdir(BASE)
sys.path.insert(0, BASE + '/v7/aft_lgb'); sys.path.insert(0, BASE + '/v7/v8_dev')
assert hashlib.sha256(open('v7/PLAN_v7.0_DRAFT_r6_decisions.md', 'rb').read()).hexdigest() == 'dadd26ef7739ed0c1d9d0f25ecace786908881b3f6810699c153bce6d18213be'
from aft_obj import nll_gh
from cs_obj import cs_nll_gh, softmax, turnbull, cells_from_edges, mask
D = 'v7/loco/data'; OUT = 'v7/v8_dev/results'; os.makedirs(OUT, exist_ok=True)
X = pd.read_csv(f'{D}/X_eval2259.csv.gz', index_col=0, dtype={0: str}); X.index = X.index.astype(str)
CLd = pd.read_csv(f'{D}/clusters.csv', dtype={'genome_id': str}).set_index('genome_id').cluster.reindex(X.index)
LAB = pd.read_csv(f'{D}/mic_intervals_eval2259.csv', dtype={'genome_id': str})
XA = X.values.astype(np.float32); GID = np.array(X.index); POS = {g: i for i, g in enumerate(GID)}; CL = CLd.values.astype(int)
SIZES = pd.Series(CL).value_counts(); CLUSTERS = sorted(SIZES.index)
DRUGS = ['gentamicin', 'tobramycin', 'amikacin']; DEPTHS = [3, 5]; CAP = 500; LR = 0.05; SEEDS = [11, 23, 37, 53, 71]; TUNE = 11
def params(depth, seed, **kw):
    p = dict(learning_rate=LR, max_depth=depth, num_leaves=min(15, 2 ** depth), min_child_samples=5, min_sum_hessian_in_leaf=0.5,
             colsample_bytree=0.5, reg_lambda=5.0, num_threads=1, verbose=-1, seed=seed, deterministic=True, force_col_wise=True)
    p.update(kw); return p
INNER = {}
for g in CLUSTERS:   # v7 §4 pairing rule (copied from v7/loco/run_loco.py)
    tr = sorted([c for c in CLUSTERS if c != g], key=lambda c: (-SIZES[c], c)); pairs = [(tr[i], tr[7 - i]) for i in range(4)]
    a = np.full(len(GID), -1)
    for j, pr in enumerate(pairs): a[np.isin(CL, pr)] = j
    INNER[g] = a
DR = {}
for d in DRUGS:
    x = LAB[LAB.drug == d]; DR[d] = (np.array([POS[g] for g in x.genome_id]), x.lo.values.astype(float), x.hi.values.astype(float))
def split(d, g, j=None):
    idx, lo, hi = DR[d]; inn = INNER[g][idx]
    if j is None: return idx, lo, hi, CL[idx] != g, CL[idx] == g
    return idx, lo, hi, (inn >= 0) & (inn != j), inn == j
def grid(lo, hi):
    clo, chi = cells_from_edges(lo, hi); return clo, chi
# ---------- M2-CS ----------
def fit_cs(Xtr, Mtr, depth, seed, rounds, Xva=None, Mva=None):
    K = Mtr.shape[1]; p0 = turnbull(Mtr); f0 = np.log(p0); hist = []
    def fobj(preds, ds):
        _, g, h = cs_nll_gh(preds, Mtr); return g, h
    dtr = lgb.Dataset(Xtr, label=np.zeros(len(Xtr)), init_score=np.tile(f0, (len(Xtr), 1)), free_raw_data=False); kw = {}
    if Xva is not None:
        dva = lgb.Dataset(Xva, label=np.zeros(len(Xva)), init_score=np.tile(f0, (len(Xva), 1)), reference=dtr)
        def fe(preds, ds): v = float(cs_nll_gh(preds, Mva)[0].mean()); hist.append(v); return 'csnll', v, False
        kw = dict(valid_sets=[dva], feval=fe)
    b = lgb.train(params(depth, seed, objective=fobj, num_class=K, metric='None'), dtr, rounds, **kw)
    return b, f0, p0, np.array(hist)
# ---------- M2-PO ----------
def po_cuts(Mtr):
    p0 = turnbull(Mtr); cum = np.clip(np.cumsum(p0)[:-1], 1e-6, 1 - 1e-6); return np.log(cum / (1 - cum))   # theta for edges e_0..e_last
def po_map(lo, hi, clo, chi, theta):
    e = chi[:-1]   # finite edges
    def m(v):
        out = np.empty(len(v))
        for i, x in enumerate(v):
            if np.isneginf(x): out[i] = -np.inf
            elif np.isposinf(x): out[i] = np.inf
            else:
                j = np.searchsorted(e, x - 1e-9)
                out[i] = theta[j] if j < len(e) and abs(e[j] - x) < 1e-6 else (theta[min(j, len(e) - 1)] if x > e[0] else -np.inf if x < e[0] - 1e-6 else theta[0])
        return out
    return m(lo), m(hi)
def fit_po(Xtr, ltr, htr, depth, seed, rounds, Xva=None, lva=None, hva=None):
    hist = []
    # nll_gh: z = (bound - T)/sigma, P = F(z_hi) - F(z_lo). With bounds = cut-points and T = eta: P(Y<=m) = F(theta_m - eta).
    def fobj(p, ds): _, g, h = nll_gh(p, ltr, htr, 1.0, 'logistic'); return g, h
    dtr = lgb.Dataset(Xtr, label=np.zeros(len(Xtr)), init_score=np.zeros(len(Xtr)), free_raw_data=False); kw = {}
    if Xva is not None:
        dva = lgb.Dataset(Xva, label=np.zeros(len(Xva)), init_score=np.zeros(len(Xva)), reference=dtr)
        def fe(p, ds): v = float(nll_gh(p, lva, hva, 1.0, 'logistic')[0].mean()); hist.append(v); return 'ponll', v, False
        kw = dict(valid_sets=[dva], feval=fe)
    b = lgb.train(params(depth, seed, objective=fobj, metric='None'), dtr, rounds, **kw)
    return b, np.array(hist)
# ---------- jobs ----------
def job_inner(a):
    arm, d, g, j, depth = a; idx, lo, hi, tr, va = split(d, g, j)
    clo, chi = grid(lo[tr], hi[tr]); Mtr = mask(lo[tr], hi[tr], clo, chi); Mva = mask(lo[va], hi[va], clo, chi)
    if arm == 'cs':
        return a, fit_cs(XA[idx[tr]], Mtr, depth, TUNE, CAP, XA[idx[va]], Mva)[3]
    th = po_cuts(Mtr); ltr, htr = po_map(lo[tr], hi[tr], clo, chi, th); lva, hva = po_map(lo[va], hi[va], clo, chi, th)
    return a, fit_po(XA[idx[tr]], ltr, htr, depth, TUNE, CAP, XA[idx[va]], lva, hva)[1]
def job_final(a):
    arm, d, g, depth, rounds = a; idx, lo, hi, tr, te = split(d, g)
    clo, chi = grid(lo[tr], hi[tr]); Mtr = mask(lo[tr], hi[tr], clo, chi); Mte = mask(lo[te], hi[te], clo, chi)
    p0 = turnbull(Mtr); te_all = np.where(CL == g)[0]   # every held-out-cluster genome (features only) for reference
    Ps = []
    for s in SEEDS:
        if arm == 'cs':
            b, f0, _, _ = fit_cs(XA[idx[tr]], Mtr, depth, s, rounds); Ps.append(softmax(b.predict(XA[idx[te]], raw_score=True) + f0))
        else:
            th = po_cuts(Mtr); ltr, htr = po_map(lo[tr], hi[tr], clo, chi, th)
            b, _ = fit_po(XA[idx[tr]], ltr, htr, depth, s, rounds); eta = b.predict(XA[idx[te]], raw_score=True)
            cdf = 1 / (1 + np.exp(-(th[None, :] - eta[:, None]))); cdf = np.c_[np.zeros(len(eta)), cdf, np.ones(len(eta))]; Ps.append(np.diff(cdf, axis=1))
    P = np.mean(Ps, 0); nll = -np.log(np.clip((P * Mte).sum(1), 1e-300, None))
    return a, dict(genome_id=GID[idx[te]], lo=lo[te], hi=hi[te], P=P, clo=clo, chi=chi, prior_src=p0, nll=nll)
if __name__ == '__main__':
    t0 = time.time(); say = lambda *m: print(time.strftime('%H:%M:%S'), *m, flush=True)
    jobs = [(arm, d, g, j, dp) for arm in ['cs', 'po'] for d in DRUGS for g in CLUSTERS for j in range(4) for dp in DEPTHS]
    with Pool(7) as pool:
        res = pool.map(job_inner, jobs, chunksize=1); say('inner done', len(res))
        H = {a: h for a, h in res}; sel = {}
        for arm in ['cs', 'po']:
            for d in DRUGS:
                for g in CLUSTERS:
                    best = None
                    for dp in DEPTHS:
                        m = np.mean([H[(arm, d, g, j, dp)] for j in range(4)], 0); r = int(np.argmin(m))
                        if best is None or m[r] < best[0]: best = (float(m[r]), dp, r + 1)
                    sel[(arm, d, g)] = dict(loss=best[0], depth=best[1], rounds=best[2])
        json.dump({'|'.join(map(str, k)): v for k, v in sel.items()}, open(f'{OUT}/selection.json', 'w'), indent=1)
        fin = pool.map(job_final, [(arm, d, g, v['depth'], v['rounds']) for (arm, d, g), v in sel.items()], chunksize=1); say('final done')
    import pickle; pickle.dump(fin, open(f'{OUT}/final_predictions.pkl', 'wb'))
    say('total s', round(time.time() - t0))
