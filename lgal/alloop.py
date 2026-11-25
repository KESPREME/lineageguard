"""Source-LOCO mini-AL loop (PLAN_v5 section 5.1 Days 3-10).

For one pseudo-target clade c: L0 = other source clades (labelled); c -> U'(70%)/T'(30%).
Arms: B0 source-only, B1 random, B3 margin, B6 TypiClust-Phylo, LICA v5.
Budget B in {0,10,20,30,40,50}, batch 10, 5 rounds. Returns per-budget metrics.

LEAKAGE: T' never enters feature selection, pool distances, sigma, catalogue pi_K,
EPIG, or facility location. Enforced by tests/test_disjointness.py.
"""
import numpy as np
from .features import FeatureBuilder
from .committee import Committee
from .distances import pool_distance, similarity
from .epig import epig, rank_norm
from . import acquire, metrics as M
from .catalogue import three_state

ARMS = ["B0_source", "B1_random", "B3_margin", "B6_typiclust", "LICA_v5"]

def _catalogue_pi(K, y_source):
    """pi_K = source P(R | catalogue tier) for graded tiers (PLAN_v5 section 2.2c)."""
    pi = {}
    for tier in ["R+", "N"]:
        m = np.array([k == tier for k in K])
        pi[tier] = float(y_source[m].mean()) if m.any() else 0.5
    return pi

def run_clade(pair, held_clade, source_clades, cfg, seed, catK, catpi, gamma=None,
              fb=None, snp_sel=None):
    """Run all arms for one held-out clade and one seed. Returns dict arm->{B:metrics}."""
    gamma = cfg.gamma if gamma is None else gamma
    rng0 = np.random.default_rng(seed)
    idx_all = np.arange(len(pair.y))
    src_mask = pair.mask(source_clades)
    held_mask = pair.mask([held_clade])
    src_idx = idx_all[src_mask]
    held_idx = idx_all[held_mask]
    # grouped split of held clade
    from .split import grouped_split
    pool_rel, test_rel = grouped_split(pair.snp[held_idx], cfg.test_frac, seed)
    pool_idx = held_idx[pool_rel]; test_idx = held_idx[test_rel]
    if len(test_idx) < 10 or len(pool_idx) < cfg.batch:
        return None
    # feature selector: fit on source L0 only (shared across arms; pilot simplification,
    # acquired batch <=50 << |L0|; confirmatory refits on L0 u A_r). Never uses T'.
    if fb is None:
        fb = FeatureBuilder(pair, cfg.n_pangenome, cfg.n_snp).fit(src_idx)
    Xtest = fb.transform(test_idx); ytest = pair.y[test_idx]
    # pool distances (pool-only), snp_sel for distance = selector snp cols
    if snp_sel is None:
        snp_sel = fb.snp_sel
    D = pool_distance(pair, pool_idx, snp_sel); sim, sigma = similarity(D)
    Kpool = np.array([catK[i] for i in pool_idx])
    results = {a: {} for a in ARMS}
    # Shared round-0 (source-only) committee: identical across arms for this (clade,seed).
    Xsrc = fb.transform(src_idx); ysrc = pair.y[src_idx]
    round0_com = Committee(cfg, seed * 131 + 0).fit(Xsrc, ysrc, np.zeros(len(src_idx), bool))
    Xpool_all = fb.transform(pool_idx)   # cache pool features (fixed)
    for arm in ARMS:
        A_mask = np.zeros(len(pool_idx), bool)   # acquired (relative to pool)
        rng = np.random.default_rng(seed * 97 + hash(arm) % 1000)
        for rnd in range(cfg.n_rounds + 1):
            B = rnd * cfg.batch
            # ---- train committee on L0 u A_r (reuse shared model at round 0) ----
            acq_idx = pool_idx[A_mask]
            if rnd == 0:
                com = round0_com
            else:
                train_idx = np.concatenate([src_idx, acq_idx])
                is_target = np.concatenate([np.zeros(len(src_idx), bool),
                                            np.ones(len(acq_idx), bool)])
                Xtr = fb.transform(train_idx); ytr = pair.y[train_idx]
                com = Committee(cfg, seed * 131 + rnd).fit(Xtr, ytr, is_target)
            p_test = com.pbar(Xtest)
            thr = 0.5
            results[arm][B] = dict(
                nauprc=M.nauprc(ytest, p_test), auroc=M.auroc(ytest, p_test),
                brier=M.brier(ytest, p_test), fsr=M.fsr(ytest, p_test, thr),
                n_pool=len(pool_idx), n_test=len(test_idx))
            if arm == "B0_source" or rnd == cfg.n_rounds:
                if arm == "B0_source":
                    break
                continue
            # ---- acquire next batch ----
            avail = list(np.where(~A_mask)[0])
            pbar_pool = com.pbar(Xpool_all)
            if arm == "B1_random":
                pick = acquire.select_random(rng, avail, cfg.batch)
            elif arm == "B3_margin":
                pick = acquire.select_margin(pbar_pool, avail, cfg.batch)
            elif arm == "B6_typiclust":
                lab_rel = list(np.where(A_mask)[0])
                pick = acquire.select_typiclust_phylo(
                    pair.snp[pool_idx][:, snp_sel], avail, lab_rel, cfg.batch, seed)
            elif arm == "LICA_v5":
                pick = _lica_select(com, fb, pair, pool_idx, A_mask, sim, Kpool,
                                    catpi, gamma, cfg, rnd, Xpool_all)
            for p in pick:
                A_mask[p] = True
    return results, dict(sigma=float(sigma), n_pool=len(pool_idx),
                         n_test=len(test_idx), n_source=len(src_idx))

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
