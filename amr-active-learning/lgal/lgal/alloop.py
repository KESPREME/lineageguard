"""Source-LOCO mini-AL loop (PLAN_v5 section 5.1 Days 3-10).

For one pseudo-target clade c: L0 = other source clades (labelled); c -> U'(70%)/T'(30%).
Arms: B0 source-only, B1 random, B3 margin, B6 TypiClust-Phylo, LICA v5.
Budget B in {0,10,20,30,40,50}, batch 10, 5 rounds. Returns per-budget metrics.

LEAKAGE: T' never enters feature selection, pool distances, sigma, catalogue pi_K,
EPIG, PPLD, B1s strata, or facility location. Enforced by tests/test_disjointness.py.
"""
import numpy as np
from .features import FeatureBuilder
from .committee import Committee
from .distances import pool_distance, similarity
from .epig import epig, rank_norm
from . import acquire, metrics as M
from .catalogue import three_state

ARMS = ["B0_source", "B1_random", "B1s_stratrandom", "B3_margin", "B6_typiclust", "LICA_v5", "PPLD"]

def _catalogue_pi(K, y_source):
    """pi_K = source P(R | catalogue tier) for graded tiers (PLAN_v5 section 2.2c)."""
    pi = {}
    for tier in ["R+", "N"]:
        m = np.array([k == tier for k in K])
        pi[tier] = float(y_source[m].mean()) if m.any() else 0.5
    return pi

def run_clade(pair, held_clade, source_clades, cfg, seed, catK, catpi, gamma=None,
              fb=None, snp_sel=None, clusters=None, catq=None, split_seed=None):
    """Run all arms for one held-out clade and one seed (PLAN_v5.1 / v6.0). Returns (results, meta)."""
    import copy, zlib
    from .split import grouped_split
    from .committee import target_weights
    from .seeds import assert_eval_rng_distinct, ARM_NAMES
    gamma = cfg.gamma if gamma is None else gamma
    idx_all = np.arange(len(pair.y))
    src_idx = idx_all[pair.mask(source_clades)]
    held_idx = idx_all[pair.mask([held_clade])]
    use_seed = seed if split_seed is None else int(split_seed)
    pool_rel, test_rel, sinfo = grouped_split(pair.snp[held_idx], cfg.test_frac, use_seed,
                                              y=pair.y[held_idx], return_info=True, cl=clusters)
    pool_idx = held_idx[pool_rel]; test_idx = held_idx[test_rel]
    if len(test_idx) < 10 or len(pool_idx) < cfg.batch or len(np.unique(pair.y[test_idx])) < 2:
        return None
    # round-0 selector on L0 only (weights 1). Never uses T'.
    if fb is None:
        fb = FeatureBuilder(pair, cfg.n_pangenome, cfg.n_snp).fit(src_idx)
    if snp_sel is None:
        snp_sel = fb.snp_sel
    ytest = pair.y[test_idx]
    # pool-only distance kernel, fixed at round 0 (PLAN_v5.1 C5)
    D = pool_distance(pair, pool_idx, snp_sel); sim, sigma = similarity(D)
    Kpool = np.array([catK[i] for i in pool_idx])
    qpool = np.array([catq[i] if catq is not None else 0.0 for i in pool_idx], float)
    gids = [pair.genome_ids[i] for i in pool_idx]
    strata, n_strata, expH = acquire.b1s_strata(gids, D, k=10)
    results = {a: {} for a in ARMS}
    ppld_hi = { }  # filled per round for PPLD
    Xsrc = fb.transform(src_idx); ysrc = pair.y[src_idx]
    round0_com = Committee(cfg, seed * 131 + 0).fit(Xsrc, ysrc, np.zeros(len(src_idx), bool))
    X0test = fb.transform(test_idx); X0pool = fb.transform(pool_idx)
    for arm in ARMS:
        A_mask = np.zeros(len(pool_idx), bool)
        rng = np.random.default_rng(seed * 97 + zlib.crc32(arm.encode()) % 1000)   # C7
        for rnd in range(cfg.n_rounds + 1):
            B = rnd * cfg.batch
            acq_idx = pool_idx[A_mask]
            if rnd == 0:
                com = round0_com; Xtest = X0test; Xpool_all = X0pool
            else:
                train_idx = np.concatenate([src_idx, acq_idx])
                is_target = np.concatenate([np.zeros(len(src_idx), bool), np.ones(len(acq_idx), bool)])
                if getattr(cfg, "refit_filter", False):          # C5: weighted refit on L0 u A_r
                    fbr = copy.copy(fb).fit(train_idx, target_weights(len(src_idx), is_target, cfg))
                else:
                    fbr = fb
                Xtr = fbr.transform(train_idx); ytr = pair.y[train_idx]
                com = Committee(cfg, seed * 131 + rnd).fit(Xtr, ytr, is_target)
                Xtest = fbr.transform(test_idx); Xpool_all = fbr.transform(pool_idx)
            p_test = com.pbar(Xtest)
            results[arm][B] = dict(nauprc=M.nauprc(ytest, p_test), auroc=M.auroc(ytest, p_test),
                                   brier=M.brier(ytest, p_test), fsr=M.fsr(ytest, p_test, 0.5),
                                   n_pool=len(pool_idx), n_test=len(test_idx),
                                   n_acq_R=int(pair.y[acq_idx].sum()))
            if arm == "B0_source":
                break
            if rnd == cfg.n_rounds:
                continue
            avail = list(np.where(~A_mask)[0])
            pbar_pool = com.pbar(Xpool_all)
            if arm == "B1_random":
                pick = acquire.select_random(rng, avail, cfg.batch)
            elif arm == "B3_margin":
                pick = acquire.select_margin(pbar_pool, avail, cfg.batch)
            elif arm == "B6_typiclust":
                pick = acquire.select_typiclust_phylo(pair.snp[pool_idx][:, snp_sel], avail,
                                                      list(np.where(A_mask)[0]), cfg.batch, seed)
            elif arm == "B1s_stratrandom":
                pick = acquire.select_b1s(rng, strata, A_mask, cfg.batch)
            elif arm == "LICA_v5":
                pick = _lica_select(com, fb, pair, pool_idx, A_mask, sim, Kpool, catpi, gamma,
                                    cfg, rnd, Xpool_all)
            elif arm == "PPLD":
                pick = acquire.select_ppld(rng, pbar_pool, qpool, Kpool, strata, A_mask, cfg.batch)
                # fraction of picks with pbar not in [0.1, 0.9]
                if pick:
                    pv = pbar_pool[np.array(pick)]
                    ppld_hi.setdefault("frac_hi", []).append(float(np.mean((pv < 0.1) | (pv > 0.9))))
            else:
                raise ValueError(arm)
            for p_ in pick:
                A_mask[p_] = True
    return results, dict(sigma=float(sigma), n_pool=len(pool_idx), n_test=len(test_idx),
                         n_source=len(src_idx), prev_test=float(ytest.mean()),
                         prev_pool=float(pair.y[pool_idx].mean()), split=sinfo,
                         test_ids=[pair.genome_ids[i] for i in test_idx],
                         b1s_n_strata=int(n_strata), b1s_expH=float(expH),
                         ppld_highconf=ppld_hi)

def _lica_select(com, fb, pair, pool_idx, A_mask, sim, Kpool, catpi, gamma, cfg, rnd, Xpool):
    n = len(pool_idx)
    unlab = ~A_mask
    # EPIG (round>=1) on 5 LGBM members; x* from unlabelled pool
    if rnd == 0:
        u_tilde = np.zeros(n)
    else:
        mp = com.member_probs(Xpool)                 # (K,n)
        xstar = np.where(unlab)[0]
        if len(xstar) > cfg.epig_xstar_max:
            xstar = np.random.default_rng(rnd).choice(xstar, cfg.epig_xstar_max, replace=False)
        ep = epig(mp, mp[:, xstar])                  # (n,)
        u_tilde = np.zeros(n)
        u_tilde[unlab] = rank_norm(ep[unlab])
    # catalogue disagreement
    pbar = com.pbar(Xpool)
    d_raw = np.zeros(n); graded = np.array([k in ("R+", "N") for k in Kpool])
    for i in range(n):
        if graded[i]:
            d_raw[i] = abs(pbar[i] - catpi.get(Kpool[i], 0.5))
    d_tilde = np.zeros(n)
    if graded.sum() >= 10:
        d_tilde[graded] = rank_norm(d_raw[graded])
    # U? -> d_tilde = u_tilde (PLAN_v5 section 2.2c)
    uq = np.array([k == "U?" for k in Kpool])
    d_tilde[uq] = u_tilde[uq]
    a = (1 - gamma) * u_tilde + gamma * d_tilde + cfg.eps0
    a = np.maximum(a, 0)
    pick = acquire.lica_lazy_greedy(a, sim, A_mask, cfg.batch)
    return pick
