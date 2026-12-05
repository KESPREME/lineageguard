# PLAN v7.0 LOCO (§3-§5) model runs. Evaluation genomes only (2,259); no dev genome loaded.
# usage: run_loco.py primary | descriptive
import os, sys, json, math, time, hashlib, threading
import numpy as np, pandas as pd, lightgbm as lgb
from multiprocessing import Pool
from scipy.optimize import minimize, minimize_scalar
from scipy.stats import norm, logistic
from sklearn.isotonic import IsotonicRegression
BASE = '/workspace/lineageguard/al_redesign'; os.chdir(BASE)
sys.path.insert(0, BASE + '/v7/aft_lgb')
assert hashlib.sha256(open('v7/aft_lgb/aft_obj.py', 'rb').read()).hexdigest() == '1e84eacba5543f41587d2ceb5992f7d881933fbeb43c52011c2fe670e3f8ee9b'
assert hashlib.sha256(open('v7/PLAN_v7.0_DRAFT_r6_decisions.md', 'rb').read()).hexdigest() == 'dadd26ef7739ed0c1d9d0f25ecace786908881b3f6810699c153bce6d18213be'
from aft_obj import nll_gh
MODE = sys.argv[1] if len(sys.argv) > 1 else 'primary'
D = 'v7/loco/data'; OUT = f'v7/loco/results_{MODE}'; os.makedirs(OUT, exist_ok=True)
X = pd.read_csv(f'{D}/X_eval2259.csv.gz', index_col=0, dtype={0: str}); X.index = X.index.astype(str)
CLd = pd.read_csv(f'{D}/clusters.csv', dtype={'genome_id': str}).set_index('genome_id').cluster.reindex(X.index)
LAB = pd.read_csv(f'{D}/mic_intervals_eval2259.csv', dtype={'genome_id': str})
assert len(X) == 2259 and CLd.notna().all()
XA = X.values.astype(np.float32); GID = np.array(X.index); POS = {g: i for i, g in enumerate(GID)}; CL = CLd.values.astype(int)
SIZES = pd.Series(CL).value_counts(); CLUSTERS = sorted(SIZES.index)
if MODE == 'primary':
    FULL = ['gentamicin', 'tobramycin', 'amikacin']
    VECTORS = [('gentamicin', 4), ('gentamicin', 8), ('tobramycin', 4), ('tobramycin', 8), ('amikacin', 16)]
    SECONDARY = True
else:
    FULL = ['piperacillin_tazobactam', 'meropenem', 'imipenem', 'cefepime']
    VECTORS = [('piperacillin_tazobactam', 16), ('piperacillin_tazobactam', 32), ('meropenem', 4), ('imipenem', 4), ('cefepime', 16)]
    A1ONLY = [('gentamicin', 16), ('tobramycin', 16), ('amikacin', 64), ('amikacin', 8)]   # M1 and (b) reused from primary run
    SECONDARY = False
DEPTHS = [3, 5]; SIGMAS = [0.5, 0.75, 1.0, 1.5, 2.0]; FAMS = ['normal', 'logistic']; CAP = 500; LR = 0.05
SEEDS = [11, 23, 37, 53, 71]; TUNE_SEED = 11; LAMS = [0.3, 1.0, 3.0, 10.0, 30.0]
def params(depth, seed, **kw):
    p = dict(learning_rate=LR, max_depth=depth, num_leaves=min(15, 2 ** depth), min_child_samples=5, min_sum_hessian_in_leaf=0.5,
             colsample_bytree=0.5, reg_lambda=5.0, num_threads=1, verbose=-1, seed=seed, deterministic=True, force_col_wise=True)
    p.update(kw); return p
# ---- inner folds per held-out cluster (§4 pairing rule; label-free) ----
INNER = {}; PAIRS = {}
for g in CLUSTERS:
    tr = sorted([c for c in CLUSTERS if c != g], key=lambda c: (-SIZES[c], c)); assert len(tr) == 8
    pairs = [(tr[i], tr[7 - i]) for i in range(4)]; PAIRS[g] = pairs
    a = np.full(len(GID), -1)
    for j, pr in enumerate(pairs): a[np.isin(CL, pr)] = j
    assert (a[CL == g] == -1).all() and (a[CL != g] >= 0).all(); INNER[g] = a
def drug_rows(drug):
    d = LAB[LAB.drug == drug]; idx = np.array([POS[g] for g in d.genome_id])
    return idx, d.lo.values.astype(float), d.hi.values.astype(float), d.k_stated.values.astype(float)
ALLD = sorted(set(FULL) | ({d for d, _ in A1ONLY} if MODE != 'primary' else set()))
DR = {d: drug_rows(d) for d in ALLD}
def dec_label(lo, hi, t):
    c = math.log2(t) - 1; y = np.full(len(lo), np.nan); y[lo >= c] = 1; y[hi <= c] = 0; return y
def subst(lo, hi, k, variant):
    if variant == 'b': return np.where(np.isfinite(hi), hi, lo + 1)          # grid-aligned: k, <=c->c, <c->c/2, >=c->c, >c->2c
    return np.where(np.isfinite(lo) & np.isfinite(hi), hi, k)                 # as stated: bound value c
def init_loc(lo, hi, sigma, fam):
    fin = np.r_[lo[np.isfinite(lo)], hi[np.isfinite(hi)]]
    r = minimize_scalar(lambda T: nll_gh(np.full(len(lo), T), lo, hi, sigma, fam)[0].sum(), bounds=(fin.min() - 5, fin.max() + 5), method='bounded', options=dict(xatol=1e-7))
    return float(r.x)
def fit_m1(Xtr, lo, hi, depth, sigma, fam, seed, rounds, Xva=None, lova=None, hiva=None):
    T0 = init_loc(lo, hi, sigma, fam)
    def fobj(p, d): _, g, h = nll_gh(p, lo, hi, sigma, fam); return g, h
    dtr = lgb.Dataset(Xtr, init_score=np.full(len(lo), T0), free_raw_data=False); hist = []; kw = {}
    if Xva is not None:
        dva = lgb.Dataset(Xva, init_score=np.full(len(lova), T0), reference=dtr)
        def fe(p, d): v = float(nll_gh(p, lova, hiva, sigma, fam)[0].mean()); hist.append(v); return 'inll', v, False
        kw = dict(valid_sets=[dva], feval=fe)
    b = lgb.train(params(depth, seed, objective=fobj, metric='None'), dtr, rounds, **kw)
    return b, T0, np.array(hist)
def split(drug, g, j=None):
    idx, lo, hi, k = DR[drug]; inn = INNER[g][idx]
    if j is None: return idx, lo, hi, k, CL[idx] != g, CL[idx] == g
    return idx, lo, hi, k, (inn >= 0) & (inn != j), inn == j
# ---- inner jobs ----
def job_m1(a):
    drug, g, j, depth, fam, sigma = a; idx, lo, hi, k, tr, va = split(drug, g, j)
    _, _, h = fit_m1(XA[idx[tr]], lo[tr], hi[tr], depth, sigma, fam, TUNE_SEED, CAP, XA[idx[va]], lo[va], hi[va]); return a, h
def job_a1(a):
    drug, t, g, j, depth = a; idx, lo, hi, k, tr, va = split(drug, g, j); y = dec_label(lo, hi, t); ok = ~np.isnan(y); tr &= ok; va &= ok
    hist = {}; dtr = lgb.Dataset(XA[idx[tr]], y[tr]); dva = lgb.Dataset(XA[idx[va]], y[va], reference=dtr)
    lgb.train(params(depth, TUNE_SEED, objective='binary', metric='binary_logloss'), dtr, CAP, valid_sets=[dva], callbacks=[lgb.record_evaluation(hist)])
    return a, np.array(hist['valid_0']['binary_logloss'])
def job_b(a):
    drug, g, j, depth, var = a; idx, lo, hi, k, tr, va = split(drug, g, j); v = subst(lo, hi, k, var); vv = v[va]; hist = []
    def fe(p, d): hist.append(float(np.mean((p - vv) ** 2))); return 'l2x', hist[-1], False
    dtr = lgb.Dataset(XA[idx[tr]], v[tr]); dva = lgb.Dataset(XA[idx[va]], vv, reference=dtr)
    lgb.train(params(depth, TUNE_SEED, objective='regression', metric='None'), dtr, CAP, valid_sets=[dva], feval=fe); return a, np.array(hist)
# inner OOF predictions at a chosen setting (for sigma_b and calibrators)
def job_oof_m1(a):
    drug, g, depth, fam, sigma, rounds = a; out = []
    for j in range(4):
        idx, lo, hi, k, tr, va = split(drug, g, j); b, T0, _ = fit_m1(XA[idx[tr]], lo[tr], hi[tr], depth, sigma, fam, TUNE_SEED, rounds)
        out.append((idx[va], b.predict(XA[idx[va]], raw_score=True) + T0))
    return a, out
def job_oof_b(a):
    drug, g, depth, rounds, var = a; out = []
    for j in range(4):
        idx, lo, hi, k, tr, va = split(drug, g, j); v = subst(lo, hi, k, var)
        b = lgb.train(params(depth, TUNE_SEED, objective='regression', metric='None'), lgb.Dataset(XA[idx[tr]], v[tr]), rounds)
        out.append((idx[va], b.predict(XA[idx[va]]), v[va]))
    return a, out
# M1-lin: ridge interval AFT
def fit_lin(Xtr, lo, hi, lam, sigma, fam):
    T0 = init_loc(lo, hi, sigma, fam); p0 = np.r_[T0, np.zeros(Xtr.shape[1])]
    def f(p):
        T = p[0] + Xtr @ p[1:]; n, g, _ = nll_gh(T, lo, hi, sigma, fam)
        return n.sum() + 0.5 * lam * p[1:] @ p[1:], np.r_[g.sum(), Xtr.T @ g + lam * p[1:]]
    r = minimize(f, p0, jac=True, method='L-BFGS-B', options=dict(maxiter=5000, gtol=1e-7)); return r.x, bool(r.success)
def job_lin(a):
    drug, g, j, lam, fam, sigma = a; idx, lo, hi, k, tr, va = split(drug, g, j)
    w, ok = fit_lin(XA[idx[tr]].astype(float), lo[tr], hi[tr], lam, sigma, fam)
    T = w[0] + XA[idx[va]].astype(float) @ w[1:]; return a, float(nll_gh(T, lo[va], hi[va], sigma, fam)[0].mean()), ok
# ---- final fits ----
def job_final_m1(a):
    drug, g, depth, fam, sigma, rounds = a; idx, lo, hi, k, tr, te = split(drug, g); Ts = []
    for s in SEEDS:
        b, T0, _ = fit_m1(XA[idx[tr]], lo[tr], hi[tr], depth, sigma, fam, s, rounds); Ts.append(b.predict(XA[idx[te]], raw_score=True) + T0)
    return a, np.array(Ts)
def job_final_a1(a):
    drug, t, g, depth, rounds = a; idx, lo, hi, k, tr, te = split(drug, g); y = dec_label(lo, hi, t); tr &= ~np.isnan(y); M = []
    for s in SEEDS:
        b = lgb.train(params(depth, s, objective='binary', metric='None'), lgb.Dataset(XA[idx[tr]], y[tr]), rounds); M.append(b.predict(XA[idx[te]], raw_score=True))
    return a, np.array(M)
def job_final_b(a):
    drug, g, depth, rounds, var = a; idx, lo, hi, k, tr, te = split(drug, g); v = subst(lo, hi, k, var); P = []
    for s in SEEDS:
        b = lgb.train(params(depth, s, objective='regression', metric='None'), lgb.Dataset(XA[idx[tr]], v[tr]), rounds); P.append(b.predict(XA[idx[te]]))
    return a, np.array(P)
def job_final_lin(a):
    drug, g, lam, fam, sigma = a; idx, lo, hi, k, tr, te = split(drug, g)
    w, ok = fit_lin(XA[idx[tr]].astype(float), lo[tr], hi[tr], lam, sigma, fam); return a, w[0] + XA[idx[te]].astype(float) @ w[1:], ok
def F_sf(z, fam): return norm.sf(z) if fam == 'normal' else logistic.sf(z)
# ---- memory monitor (process tree RSS) ----
PEAK = [0]
def tree_rss():
    me = os.getpid(); tot = 0
    for p in os.listdir('/proc'):
        if not p.isdigit(): continue
        try:
            st = open(f'/proc/{p}/stat').read().split(); 
            if int(p) == me or int(st[3]) == me: tot += int(open(f'/proc/{p}/statm').read().split()[1]) * 4096
        except Exception: pass
    return tot
def monitor():
    while True: PEAK[0] = max(PEAK[0], tree_rss()); time.sleep(2)
def best_over(H):   # H: mean inner curve -> (loss, rounds)
    r = int(np.argmin(H)); return float(H[r]), r + 1
if __name__ == '__main__':
    threading.Thread(target=monitor, daemon=True).start()
    t0 = time.time(); log = open(f'{OUT}/run.log', 'a')
    def say(*s):
        msg = time.strftime('%H:%M:%S') + ' ' + ' '.join(map(str, s)) + f' | peakRSS {PEAK[0] / 2**30:.2f} GiB'; print(msg, flush=True); log.write(msg + '\n'); log.flush()
    say('start', MODE, 'pairs', {int(g): [tuple(map(int, p)) for p in PAIRS[g]] for g in CLUSTERS})
    sel = {'M1': {}, 'a1': {}, 'b': {}, 'bstated': {}, 'lin': {}}
    VAR = ['b', 'bstated'] if SECONDARY else ['b']
    with Pool(7) as pool:
        jb = [(d, g, j, dp, var) for d in FULL for g in CLUSTERS for j in range(4) for dp in DEPTHS for var in VAR]
        rb = pool.map(job_b, jb); say('b inner done', len(jb))
        a1v = VECTORS + (A1ONLY if MODE != 'primary' else [])
        ja1 = [(d, t, g, j, dp) for d, t in a1v for g in CLUSTERS for j in range(4) for dp in DEPTHS]
        ra1 = pool.map(job_a1, ja1); say('a1 inner done', len(ja1))
        jm1 = [(d, g, j, dp, f, s) for d in FULL for g in CLUSTERS for j in range(4) for dp in DEPTHS for f in FAMS for s in SIGMAS]
        rm1 = pool.map(job_m1, jm1, chunksize=4); say('M1 inner done', len(jm1))
        RM1 = {a: h for a, h in rm1}; RB = {a: h for a, h in rb}; RA1 = {a: h for a, h in ra1}
        for d in FULL:
            for g in CLUSTERS:
                best = None
                for dp in DEPTHS:
                    for f in FAMS:
                        for s in SIGMAS:
                            L, r = best_over(np.vstack([RM1[(d, g, j, dp, f, s)] for j in range(4)]).mean(0))
                            if best is None or L < best[0]: best = (L, dp, f, s, r)
                sel['M1'][(d, g)] = dict(loss=best[0], depth=best[1], family=best[2], sigma=best[3], rounds=best[4])
                for var in VAR:
                    bb = None
                    for dp in DEPTHS:
                        L, r = best_over(np.vstack([RB[(d, g, j, dp, var)] for j in range(4)]).mean(0))
                        if bb is None or L < bb[0]: bb = (L, dp, r)
                    sel[var][(d, g)] = dict(loss=bb[0], depth=bb[1], rounds=bb[2])
        for d, t in a1v:
            for g in CLUSTERS:
                ba = None
                for dp in DEPTHS:
                    L, r = best_over(np.vstack([RA1[(d, t, g, j, dp)] for j in range(4)]).mean(0))
                    if ba is None or L < ba[0]: ba = (L, dp, r)
                sel['a1'][(d, t, g)] = dict(loss=ba[0], depth=ba[1], rounds=ba[2])
        del rm1, RM1; say('selection done')
        # inner OOF at chosen settings
        ob = pool.map(job_oof_b, [(d, g, sel[var][(d, g)]['depth'], sel[var][(d, g)]['rounds'], var) for d in FULL for g in CLUSTERS for var in VAR])
        OOFB = {}
        for (d, g, dp, r, var), out in ob:
            res = np.concatenate([p - v for _, p, v in out]); sel[var][(d, g)].update(sigma_b=float(res.std()), n_inner_oof=int(len(res)))
            OOFB[(d, g, var)] = (np.concatenate([i for i, _, _ in out]), np.concatenate([p for _, p, _ in out]))
        OOFM = {}
        if SECONDARY:
            om = pool.map(job_oof_m1, [(d, g, v['depth'], v['family'], v['sigma'], v['rounds']) for (d, g), v in sel['M1'].items()])
            for a, out in om: OOFM[(a[0], a[1])] = (np.concatenate([i for i, _ in out]), np.concatenate([p for _, p in out]))
            jl = [(d, g, j, lam, sel['M1'][(d, g)]['family'], sel['M1'][(d, g)]['sigma']) for d in FULL for g in CLUSTERS for j in range(4) for lam in LAMS]
            rl = pool.map(job_lin, jl); RL = {a: (v, ok) for a, v, ok in rl}
            for d in FULL:
                for g in CLUSTERS:
                    sc = {lam: np.mean([RL[(d, g, j, lam, sel['M1'][(d, g)]['family'], sel['M1'][(d, g)]['sigma'])][0] for j in range(4)]) for lam in LAMS}
                    lam = min(sc, key=sc.get); sel['lin'][(d, g)] = dict(lam=lam, loss=float(sc[lam]), all_inner_converged=all(RL[(d, g, j, l, sel['M1'][(d, g)]['family'], sel['M1'][(d, g)]['sigma'])][1] for j in range(4) for l in LAMS))
            say('OOF + lin inner done')
        fm1 = pool.map(job_final_m1, [(d, g, v['depth'], v['family'], v['sigma'], v['rounds']) for (d, g), v in sel['M1'].items()])
        fa1 = pool.map(job_final_a1, [(d, t, g, v['depth'], v['rounds']) for (d, t, g), v in sel['a1'].items()])
        fb = pool.map(job_final_b, [(d, g, sel[var][(d, g)]['depth'], sel[var][(d, g)]['rounds'], var) for d in FULL for g in CLUSTERS for var in VAR])
        fl = pool.map(job_final_lin, [(d, g, v['lam'], sel['M1'][(d, g)]['family'], sel['M1'][(d, g)]['sigma']) for (d, g), v in sel['lin'].items()]) if SECONDARY else []
        say('final fits done')
    FB = {(a[0], a[1], a[4]): P for a, P in fb}; FL = {(a[0], a[1]): (T, ok) for a, T, ok in fl}
    rows = []
    for a, Ts in fm1:
        d, g = a[0], a[1]; idx, lo, hi, k, tr, te = split(d, g); sm = sel['M1'][(d, g)]
        fam = sm['family']; adj = math.sqrt(3) / math.pi if fam == 'logistic' else 1.0
        for i, gi in enumerate(idx[te]):
            r = dict(genome_id=GID[gi], cluster=g, drug=d, lo=lo[te][i], hi=hi[te][i], k_stated=k[te][i], family=fam, sigma=sm['sigma'], T=Ts[:, i].mean(),
                     **{f'T_s{s}': Ts[j, i] for j, s in enumerate(SEEDS)}, yhat_b=FB[(d, g, 'b')].mean(0)[i], sigma_b=sel['b'][(d, g)]['sigma_b'], s_b=sel['b'][(d, g)]['sigma_b'] * adj)
            if SECONDARY:
                r.update(yhat_bs=FB[(d, g, 'bstated')].mean(0)[i], s_bs=sel['bstated'][(d, g)]['sigma_b'] * adj, T_lin=FL[(d, g)][0][i])
            rows.append(r)
    O = pd.DataFrame(rows); O.to_csv(f'{OUT}/heldout_drug_level.csv', index=False)
    # vector-level probabilities
    A1M = {}
    for a, M in fa1:
        d, t, g = a[0], a[1], a[2]; idx, lo, hi, k, tr, te = split(d, g)
        for gi, mm in zip(idx[te], M.mean(0)): A1M[(d, t, GID[gi])] = mm
    vrows = []; bsref = {}
    for d, t in a1v:
        if d not in set(O.drug):
            Op = pd.read_csv('v7/loco/results_primary/heldout_drug_level.csv', dtype={'genome_id': str}); sub = Op[Op.drug == d].copy()
        else: sub = O[O.drug == d].copy()
        c = math.log2(t) - 1; sub['t'] = t; sub['y'] = dec_label(sub.lo.values, sub.hi.values, t)
        sub['p_m1'] = [F_sf((c - T_) / s_, f_) for T_, s_, f_ in zip(sub['T'], sub.sigma, sub.family)]
        sub['p_m1_meanp'] = np.mean([[F_sf((c - T_) / s_, f_) for T_, s_, f_ in zip(sub[f'T_s{s}'], sub.sigma, sub.family)] for s in SEEDS], axis=0)
        sub['p_b'] = [F_sf((math.log2(t) - 0.5 - yb) / sb_, f_) for yb, sb_, f_ in zip(sub.yhat_b, sub.s_b, sub.family)]
        sub['p_bN'] = norm.sf((math.log2(t) - 0.5 - sub.yhat_b.values) / sub.sigma_b.values)
        sub['m_a1'] = [A1M[(d, t, gid)] for gid in sub.genome_id]; sub['p_a1'] = 1 / (1 + np.exp(-sub.m_a1))
        if SECONDARY:
            sub['p_bstated'] = [F_sf((math.log2(t) - 0.5 - yb) / sb_, f_) for yb, sb_, f_ in zip(sub.yhat_bs, sub.s_bs, sub.family)]
            sub['p_m1lin'] = [F_sf((c - T_) / s_, f_) for T_, s_, f_ in zip(sub['T_lin'], sub.sigma, sub.family)]
            pc, pbc = np.full(len(sub), np.nan), np.full(len(sub), np.nan)
            for g in CLUSTERS:
                m = (sub.cluster == g).values
                idx, lo, hi, k, tr, te = split(d, g); ylab = dec_label(lo, hi, t); yo = pd.Series(ylab, index=idx)
                for key, src, col, dst in [('m1', OOFM[(d, g)], 'T', pc), ('b', OOFB[(d, g, 'b')], 'yhat_b', pbc)]:
                    ii, pp = src; yy = yo.reindex(ii).values; ok = ~np.isnan(yy)
                    iso = IsotonicRegression(increasing=True, out_of_bounds='clip', y_min=0, y_max=1).fit(pp[ok], yy[ok]); dst[m] = iso.predict(sub[col].values[m])
            sub['p_m1cal'] = pc; sub['p_bcal'] = pbc
        for g in CLUSTERS:
            idx, lo, hi, k, tr, te = split(d, g); yt = dec_label(lo[tr], hi[tr], t); yt = yt[~np.isnan(yt)]
            bsref[f'{d}|{t}|{g}'] = dict(pihat_train=float(yt.mean()), n_train_decidable=int(len(yt)), bs_ref=float(yt.mean() * (1 - yt.mean())))
        vrows.append(sub)
    V = pd.concat(vrows); V.to_csv(f'{OUT}/heldout_vector_level.csv', index=False)
    json.dump(bsref, open(f'{OUT}/bs_ref.json', 'w'), indent=1)
    json.dump({arm: {'|'.join(map(str, k)): v for k, v in dd.items()} for arm, dd in sel.items()}, open(f'{OUT}/selection.json', 'w'), indent=1)
    say('done', round(time.time() - t0), 's'); json.dump(dict(peak_rss_gib=PEAK[0] / 2**30, seconds=time.time() - t0), open(f'{OUT}/resources.json', 'w'))
