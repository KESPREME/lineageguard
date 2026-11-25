"""Acquisition arms (PLAN_v5 section 4.1) and LICA v5 facility location (section 2.3)."""
import numpy as np
from sklearn.cluster import KMeans

def facility_marginal_add(S_new_sim, cov):
    return np.maximum(0.0, S_new_sim - cov)

def lica_lazy_greedy(a, sim, A_mask, b):
    """Maximise F(S)=sum_j a_j max_{i in S u A} sim_ij via CELF lazy greedy.
    a: (n,) node weights; sim: (n,n) pool similarity; A_mask: bool already-labelled in pool.
    Returns indices (into pool) of the b selected points. (1-1/e) per round
    (Nemhauser, Wolsey & Fisher 1978; Minoux 1978 lazy evaluation)."""
    import heapq
    n = len(a)
    cov = (sim[:, A_mask].max(1) if A_mask.any() else np.zeros(n))
    heap = []
    for i in range(n):
        if A_mask[i]:
            continue
        g = float(np.dot(a, facility_marginal_add(sim[:, i], cov)))
        heapq.heappush(heap, (-g, i, 0))          # (neg gain, idx, version seen)
    selected = []
    chosen = set()
    version = 0
    while heap and len(selected) < b:
        negg, i, ver = heapq.heappop(heap)
        if i in chosen:
            continue
        if ver == version:                         # gain is current -> accept (lazy eval)
            selected.append(i); chosen.add(i)
            cov = np.maximum(cov, sim[:, i])
            version += 1
        else:                                      # stale -> recompute, re-push
            g = float(np.dot(a, facility_marginal_add(sim[:, i], cov)))
            heapq.heappush(heap, (-g, i, version))
    return selected

def select_random(rng, avail, b):
    return list(rng.choice(avail, size=min(b, len(avail)), replace=False))

def select_margin(pbar, avail, b):
    m = np.abs(pbar[avail] - 0.5)
    order = np.argsort(m)
    return [avail[i] for i in order[:b]]

def select_typiclust_phylo(X_snp, avail, labelled, b, seed):
    """Low-budget typicality clustering in pool genetic space (Hacohen et al. 2022),
    restricted to the pool. Cluster into |labelled|+b clusters; from clusters with no
    labelled point, pick the most typical (densest) sample."""
    n_clusters = min(len(labelled) + b, len(avail) + len(labelled))
    n_clusters = max(n_clusters, b)
    idx_all = np.array(sorted(set(avail) | set(labelled)))
    km = KMeans(n_clusters=min(n_clusters, len(idx_all)), random_state=seed, n_init=3)
    lab = km.fit_predict(X_snp[idx_all].astype(np.float32))
    cl_of = {g: lab[k] for k, g in enumerate(idx_all)}
    lab_clusters = set(cl_of[g] for g in labelled)
    # typicality = 1/mean dist to k nearest in same cluster (approx by cluster density)
    chosen = []
    # order uncovered clusters by size desc
    from collections import Counter, defaultdict
    members = defaultdict(list)
    for g in avail:
        members[cl_of[g]].append(g)
    order = sorted([c for c in members if c not in lab_clusters],
                   key=lambda c: -len(members[c]))
    order += sorted([c for c in members if c in lab_clusters], key=lambda c: -len(members[c]))
    ci = 0
    while len(chosen) < b and order:
        c = order[ci % len(order)]; ci += 1
        pool_c = [g for g in members[c] if g not in chosen]
        if not pool_c:
            order.remove(c); ci = 0; continue
        # densest point = closest to cluster centroid
        Xc = X_snp[pool_c].astype(np.float32)
        cen = Xc.mean(0)
        d = ((Xc - cen) ** 2).sum(1)
        chosen.append(pool_c[int(np.argmin(d))])
        if len([g for g in members[c] if g not in chosen]) == 0:
            order.remove(c); ci = 0
    return chosen[:b]
