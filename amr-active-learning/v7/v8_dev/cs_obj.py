# Censored-softmax (set-valued multinomial) objective for LightGBM multiclass, and Turnbull NPMLE. v8 exploratory.
import numpy as np
def softmax(F):
    F = F - F.max(1, keepdims=True); E = np.exp(F); return E / E.sum(1, keepdims=True)
def cs_nll_gh(F, M):
    """F: (n,K) raw scores; M: (n,K) 0/1 mask of cells inside each row's interval. Returns nll (n,), grad (n,K), hess (n,K)."""
    P = softmax(F); PS = P * M; s = PS.sum(1, keepdims=True); Q = PS / s
    return -np.log(s[:, 0]), P - Q, np.maximum(P * (1 - P), 1e-6)
def turnbull(M, iters=5000, tol=1e-12):
    K = M.shape[1]; p = np.full(K, 1.0 / K)
    for _ in range(iters):
        w = M * p; w /= w.sum(1, keepdims=True); pn = w.mean(0)
        if np.abs(pn - p).max() < tol: p = pn; break
        p = pn
    return np.clip(p, 1e-6, None) / np.clip(p, 1e-6, None).sum()
def cells_from_edges(lo, hi):
    e = np.unique(np.r_[lo[np.isfinite(lo)], hi[np.isfinite(hi)]])
    clo = np.r_[-np.inf, e]; chi = np.r_[e, np.inf]; return clo, chi
def mask(lo, hi, clo, chi):
    M = (clo[None, :] >= lo[:, None] - 1e-9) & (chi[None, :] <= hi[:, None] + 1e-9)
    bad = M.sum(1) == 0      # interval contains no whole cell (only possible for held-out rows off the training grid): use overlapping cells
    if bad.any():
        M[bad] = (chi[None, :] > lo[bad, None]) & (clo[None, :] < hi[bad, None])
    return M.astype(float)
def em_prior_shift(P, prior_src, iters=1000, tol=1e-8):
    """Saerens et al. (2002) EM on an unlabeled batch. P (n,K) source posteriors. Returns adapted posteriors and target prior."""
    pt = prior_src.copy(); w = np.ones_like(pt)
    for it in range(iters):
        A = P * (pt / prior_src); A /= A.sum(1, keepdims=True); pn = A.mean(0)
        if np.abs(pn - pt).max() < tol: pt = pn; break
        pt = pn
    A = P * (pt / prior_src); A /= A.sum(1, keepdims=True); return A, pt, it
if __name__ == '__main__':
    rng = np.random.default_rng(0); n, K = 200, 6; F = rng.normal(size=(n, K)); M = (rng.random((n, K)) < 0.4).astype(float); M[np.arange(n), rng.integers(0, K, n)] = 1
    nll, g, h = cs_nll_gh(F, M); e = 1e-6; G = np.zeros_like(F); H = np.zeros_like(F)
    for k in range(K):
        Fp = F.copy(); Fp[:, k] += e; Fm = F.copy(); Fm[:, k] -= e
        G[:, k] = (cs_nll_gh(Fp, M)[0] - cs_nll_gh(Fm, M)[0]) / (2 * e)
        H[:, k] = (cs_nll_gh(Fp, M)[1][:, k] - cs_nll_gh(Fm, M)[1][:, k]) / (2 * e)
    print('max |grad - fd|', np.abs(G - g).max(), '| exact diag hess vs used (p(1-p)) max diff', np.abs(H - h).max(), '| exact diag hess min', H.min())
    # Turnbull recovery
    K = 5; ptrue = np.array([.4, .05, .05, .2, .3]); z = rng.choice(K, 20000, p=ptrue); M = np.zeros((20000, K)); M[np.arange(20000), z] = 1
    cen = rng.random(20000) < 0.5; M[cen & (z <= 1)] = np.r_[1, 1, 0, 0, 0]; print('turnbull', turnbull(M).round(3), ptrue)
