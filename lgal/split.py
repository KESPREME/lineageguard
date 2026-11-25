"""Grouped 70/30 pool/test split by single-linkage clusters (PLAN_v5 section 3 item 3).

Cutoff = 5th percentile of the within-clade core-SNP (Hamming) distance distribution.
Whole clusters are assigned to test until ~test_frac is reached, so near-duplicates do
not straddle U'/T'. BioProject blocking is not applied in the pilot (BioProject field is
absent from the Yu checkm metadata; logged in PILOT_REPORT.md)."""
import numpy as np
from scipy.spatial.distance import pdist, squareform
from scipy.cluster.hierarchy import linkage, fcluster

def grouped_split(snp_rows, test_frac=0.30, seed=0):
    n = snp_rows.shape[0]
    X = snp_rows.astype(np.float32)
    d = pdist(X, metric="hamming")
    if d.size == 0:
        return np.ones(n, bool), np.zeros(n, bool)
    thr = np.percentile(d, 5)
    Z = linkage(d, method="single")
    cl = fcluster(Z, t=max(thr, 1e-6), criterion="distance")
    rng = np.random.default_rng(seed)
    clusters = list(set(cl)); rng.shuffle(clusters)
    test = np.zeros(n, bool); ntest = 0; target = int(round(test_frac * n))
    for c in clusters:
        m = cl == c
        if ntest < target:
            test |= m; ntest += m.sum()
    pool = ~test
    return pool, test
