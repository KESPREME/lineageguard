# v8 EXPLORATORY round 2 (PROTOTYPE_PRESPEC.md Addendum A): cs-bp, cs-sel, cs-bp-sel. Post-hoc variants; not a test.
import os, sys, json, math, time, pickle
import numpy as np, lightgbm as lgb
from multiprocessing import Pool
sys.path.insert(0, '/workspace/lineageguard/al_redesign/v7/v8_dev')
import run_v8_proto as P0
from cs_obj import cs_nll_gh, softmax, turnbull, mask
OUT = 'v7/v8_dev/results_round2'; os.makedirs(OUT, exist_ok=True)
BP = {'gentamicin': [2, 4, 8, 16], 'tobramycin': [2, 4, 8, 16], 'amikacin': [4, 8, 16, 32, 64]}
SELV = {'gentamicin': [4, 8, 16], 'tobramycin': [4, 8, 16], 'amikacin': [16, 64]}
def grid_for(variant, d, lo, hi):
    if variant.startswith('bp'):
        e = np.array([math.log2(t) - 1 for t in BP[d]], float)
    else:
        e = np.unique(np.r_[lo[np.isfinite(lo)], hi[np.isfinite(hi)]])
    return np.r_[-np.inf, e], np.r_[e, np.inf]
def mk(variant, lo, hi, clo, chi):
    if variant.startswith('bp'):
        return ((chi[None, :] > lo[:, None] + 1e-9) & (clo[None, :] < hi[:, None] - 1e-9)).astype(float)   # outer coarsening
    return mask(lo, hi, clo, chi)
def dec(lo, hi, t):
    c = math.log2(t) - 1; y = np.full(len(lo), np.nan); y[lo >= c] = 1; y[hi <= c] = 0; return y
def fit(Xtr, Mtr, depth, seed, rounds, Xva=None, Mva=None, Yva=None, Sva=None):
    K = Mtr.shape[1]; f0 = np.log(turnbull(Mtr)); hn, hb = [], []
    def fobj(p, ds): _, g, h = cs_nll_gh(p, Mtr); return g, h
    dtr = lgb.Dataset(Xtr, label=np.zeros(len(Xtr)), init_score=np.tile(f0, (len(Xtr), 1)), free_raw_data=False); kw = {}
    if Xva is not None:
        dva = lgb.Dataset(Xva, label=np.zeros(len(Xva)), init_score=np.tile(f0, (len(Xva), 1)), reference=dtr)
        def fe(p, ds):
            hn.append(float(cs_nll_gh(p, Mva)[0].mean())); Pp = softmax(p)
            bs = [np.nanmean(((Pp[:, s].sum(1) - y) ** 2)[~np.isnan(y)]) for y, s in zip(Yva, Sva)]; hb.append(float(np.mean(bs))); return 'x', hn[-1], False
        kw = dict(valid_sets=[dva], feval=fe)
    b = lgb.train(P0.params(depth, seed, objective=fobj, num_class=K, metric='None'), dtr, rounds, **kw)
    return b, f0, np.array(hn), np.array(hb)
def job_inner(a):
    variant, d, g, j, depth = a; idx, lo, hi, tr, va = P0.split(d, g, j); clo, chi = grid_for(variant, d, lo[tr], hi[tr])
    Yva = [dec(lo[va], hi[va], t) for t in SELV[d]]; Sva = [clo >= math.log2(t) - 1 - 1e-9 for t in SELV[d]]
    _, _, hn, hb = fit(P0.XA[idx[tr]], mk(variant, lo[tr], hi[tr], clo, chi), depth, P0.TUNE, P0.CAP, P0.XA[idx[va]], mk(variant, lo[va], hi[va], clo, chi), Yva, Sva)
    return a, hn, hb
def job_final(a):
    variant, d, g, depth, rounds = a; idx, lo, hi, tr, te = P0.split(d, g); clo, chi = grid_for(variant, d, lo[tr], hi[tr]); Mtr = mk(variant, lo[tr], hi[tr], clo, chi)
    Ps = []
    for s in P0.SEEDS:
        b, f0, _, _ = fit(P0.XA[idx[tr]], Mtr, depth, s, rounds); Ps.append(softmax(b.predict(P0.XA[idx[te]], raw_score=True) + f0))
    return a, dict(genome_id=P0.GID[idx[te]], lo=lo[te], hi=hi[te], P=np.mean(Ps, 0), clo=clo, chi=chi, prior_src=turnbull(Mtr))
if __name__ == '__main__':
    t0 = time.time(); say = lambda *m: print(time.strftime('%H:%M:%S'), *m, flush=True)
    jobs = [(v, d, g, j, dp) for v in ['full', 'bp'] for d in P0.DRUGS for g in P0.CLUSTERS for j in range(4) for dp in P0.DEPTHS]
    with Pool(7) as pool:
        res = pool.map(job_inner, jobs, chunksize=1); say('inner done')
        H = {a: (hn, hb) for a, hn, hb in res}; sel = {}
        for v, crit, name in [('bp', 0, 'cs-bp'), ('full', 1, 'cs-sel'), ('bp', 1, 'cs-bp-sel')]:
            for d in P0.DRUGS:
                for g in P0.CLUSTERS:
                    best = None
                    for dp in P0.DEPTHS:
                        m = np.mean([H[(v, d, g, j, dp)][crit] for j in range(4)], 0); r = int(np.argmin(m))
                        if best is None or m[r] < best[0]: best = (float(m[r]), dp, r + 1)
                    sel[(name, d, g)] = dict(variant=v, loss=best[0], depth=best[1], rounds=best[2])
        json.dump({'|'.join(map(str, k)): v for k, v in sel.items()}, open(f'{OUT}/selection.json', 'w'), indent=1)
        fin = pool.map(job_final, [(v['variant'], d, g, v['depth'], v['rounds']) for (n, d, g), v in sel.items()], chunksize=1); say('final done')
    names = list(sel.keys()); fin = [((n[0], n[1], n[2]), o) for n, (a, o) in zip(names, fin)]
    pickle.dump(fin, open(f'{OUT}/final_predictions.pkl', 'wb')); say('total s', round(time.time() - t0))
