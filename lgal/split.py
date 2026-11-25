"""Constrained grouped 70/30 pool/test split (PLAN_v5.1 section C4).

Within-clade single-linkage clusters at the 5th-percentile Hamming cutoff; whole clusters only.
Accept a draw if n_test in [0.27n, 0.33n] and |pi_test - pi_clade| <= 0.05; up to 500 draws seeded
by (seed, k); clusters that would push n_test above 0.33n are skipped. If no draw passes, the draw
minimising |n_test/n-0.30|/0.03 + |dpi|/0.05 is used and flagged. Labels of the held-out clade
enter only this prevalence check."""
import numpy as np
from scipy.spatial.distance import pdist
from scipy.cluster.hierarchy import linkage, fcluster

def clusters_of(snp_rows):
    d = pdist(snp_rows.astype(np.float32), metric="hamming")
    if d.size == 0:
        return np.ones(snp_rows.shape[0], int)
    thr = np.percentile(d, 5)
    return fcluster(linkage(d, method="single"), t=max(thr, 1e-6), criterion="distance")

def grouped_split(snp_rows, test_frac=0.30, seed=0, y=None, lo=0.27, hi=0.33, dprev=0.05,
                  max_draws=500, return_info=False, cl=None):
    n = snp_rows.shape[0]
    if cl is None:
        cl = clusters_of(snp_rows)
    ids, sizes = np.unique(cl, return_counts=True)
    pi = float(np.mean(y)) if y is not None else None
    best = None
    for k in range(max_draws):
        rng = np.random.default_rng([seed, k]); order = rng.permutation(len(ids))
        test = np.zeros(n, bool); nt = 0; target = int(round(test_frac * n))
        for j in order:
            if nt >= target: break
            if nt + sizes[j] > hi * n: continue
            test |= (cl == ids[j]); nt += sizes[j]
        frac = nt / n
        dp = abs(float(np.mean(y[test])) - pi) if (y is not None and nt) else 0.0
        ok = (lo <= frac <= hi) and (y is None or dp <= dprev)
        score = abs(frac - test_frac) / 0.03 + (dp / dprev if y is not None else 0)
        if best is None or score < best[0]:
            best = (score, test.copy(), k, frac, dp)
        if ok:
            best = (score, test, k, frac, dp); break
    _, test, k, frac, dp = best
    info = dict(draw=int(k), test_frac=float(frac), dprev=float(dp), constrained_ok=bool(ok),
                n_clusters=int(len(ids)))
    if return_info:
        return ~test, test, info
    return ~test, test
