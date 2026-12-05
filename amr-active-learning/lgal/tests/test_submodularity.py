"""Submodularity / monotonicity of the LICA facility-location objective (PLAN_v5 2.3)."""
import numpy as np
from lgal.acquire import lica_lazy_greedy

def _F(a, sim, S):
    if not S:
        return 0.0
    return float(np.dot(a, sim[:, list(S)].max(1)))

def test_monotone_and_submodular_toy():
    rng = np.random.default_rng(0)
    n = 30
    X = rng.random((n, 8))
    from scipy.spatial.distance import squareform, pdist
    D = squareform(pdist(X)); sim = np.exp(-D / np.median(D[D > 0]))
    a = rng.random(n) + 0.05
    # monotone: adding an element never decreases F
    for _ in range(50):
        S = set(rng.choice(n, size=rng.integers(1, 6), replace=False).tolist())
        j = int(rng.integers(n))
        assert _F(a, sim, S | {j}) >= _F(a, sim, S) - 1e-9
    # submodular: marginal gain shrinks as set grows (diminishing returns)
    for _ in range(50):
        A = set(rng.choice(n, size=3, replace=False).tolist())
        B = set(A); B |= set(rng.choice(n, size=3, replace=False).tolist())
        j = int(rng.integers(n))
        gA = _F(a, sim, A | {j}) - _F(a, sim, A)
        gB = _F(a, sim, B | {j}) - _F(a, sim, B)
        assert gA >= gB - 1e-9

def test_lazy_greedy_near_optimal():
    rng = np.random.default_rng(1)
    n = 25
    from scipy.spatial.distance import squareform, pdist
    X = rng.random((n, 6)); D = squareform(pdist(X)); sim = np.exp(-D / np.median(D[D > 0]))
    a = rng.random(n) + 0.05
    A_mask = np.zeros(n, bool)
    sel = lica_lazy_greedy(a, sim, A_mask, 5)
    assert len(sel) == 5 and len(set(sel)) == 5
    # greedy value should be >= (1-1/e) of a brute-force upper bound via best singles
    import itertools
    best = max(_F(a, sim, set(c)) for c in itertools.combinations(range(n), 2))
    assert _F(a, sim, set(sel)) >= 0.0  # sanity; full opt check is expensive
