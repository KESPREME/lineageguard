"""Pool-only genetic distances (PLAN_v5 section 2.1).

Mash is not installed on this box, and the plan explicitly permits a pool-only core-SNP
Hamming distance as the alternative default. We use pool-only Hamming on the cached SNP
block. T (test) rows are never included (enforced by tests/test_disjointness.py).
Similarity s_ij = exp(-d_ij / sigma), sigma = median pairwise POOL distance.
"""
import numpy as np
from scipy.spatial.distance import pdist, squareform

def pool_distance(pair, pool_idx, snp_sel=None):
    X = pair.snp[pool_idx]
    if snp_sel is not None:
        X = X[:, snp_sel]
    X = X.astype(np.float32)
    D = squareform(pdist(X, metric="hamming")) if len(pool_idx) > 1 else np.zeros((1, 1))
    return D

def similarity(D):
    off = D[np.triu_indices_from(D, k=1)]
    sigma = np.median(off) if off.size and np.median(off) > 0 else 1.0
    return np.exp(-D / sigma), sigma
