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


def b1s_strata(genome_ids, D, k=10):
    """Average-linkage maxclust=k on pool-only D, rows sorted by genome_id (PLAN_v6.0 §7.6).
    Returns labels aligned to the original (unsorted) row order, plus n_strata and exp(H)."""
    from scipy.cluster.hierarchy import linkage, fcluster
    from scipy.spatial.distance import squareform
    n = len(genome_ids)
    order = np.argsort(np.array(genome_ids))
    inv = np.empty(n, int); inv[order] = np.arange(n)
    Ds = D[np.ix_(order, order)]
    if n < 2:
        labels = np.ones(n, int)
    else:
        # condensed from sorted square form; diagonal is 0
        condensed = squareform(Ds, checks=False)
        Z = linkage(condensed, method="average")
        lab_sorted = fcluster(Z, t=k, criterion="maxclust")
        labels = lab_sorted[inv]
    _, counts = np.unique(labels, return_counts=True)
    p = counts / counts.sum()
    H = float(-(p * np.log(p)).sum()) if len(p) else 0.0
    return labels, int(len(counts)), float(np.exp(H))


def hamilton_quotas(n_g, b, rng):
    n_g = np.asarray(n_g, int)
    total = int(n_g.sum())
    if total <= 0 or b <= 0:
        return np.zeros_like(n_g)
    raw = n_g * (b / total)
    q = np.floor(raw).astype(int)
    # do not request more than available
    q = np.minimum(q, n_g)
    rem = int(b - q.sum())
    frac = raw - np.floor(raw)
    # remainder ties broken by arm RNG: jitter
    jitter = rng.random(len(n_g)) * 1e-12
    # only strata that still have capacity
    cap = n_g - q
    score = np.where(cap > 0, frac + jitter, -1.0)
    while rem > 0 and (cap > 0).any():
        i = int(np.argmax(score))
        if cap[i] <= 0:
            break
        q[i] += 1
        cap[i] -= 1
        if cap[i] <= 0:
            score[i] = -1.0
        rem -= 1
    return q


def select_b1s(rng, labels, A_mask, b):
    """Proportional (Hamilton) allocation over fixed strata; uniform without replacement."""
    unlab = np.where(~A_mask)[0]
    if len(unlab) == 0:
        return []
    strata = np.unique(labels)
    n_g = np.array([int((~A_mask & (labels == g)).sum()) for g in strata])
    q = hamilton_quotas(n_g, b, rng)
    chosen = []
    shortfall = 0
    leftover = []
    for g, qi, ni in zip(strata, q, n_g):
        avail = np.where(~A_mask & (labels == g))[0]
        take = int(min(qi, len(avail)))
        if take:
            pick = list(rng.choice(avail, size=take, replace=False))
            chosen.extend(int(x) for x in pick)
        shortfall += int(qi - take)
        leftover.append(avail)
    # reallocate shortfall over non-empty remaining
    if len(chosen) < b:
        rest = [i for i in np.where(~A_mask)[0] if i not in set(chosen)]
        extra = min(b - len(chosen), len(rest))
        if extra:
            # proportional over remaining counts
            labs_rest = labels[rest]
            st, ct = np.unique(labs_rest, return_counts=True)
            q2 = hamilton_quotas(ct, extra, rng)
            used = set(chosen)
            for g, qi in zip(st, q2):
                avail = [i for i in rest if labels[i] == g and i not in used]
                take = min(int(qi), len(avail))
                if take:
                    pick = list(rng.choice(avail, size=take, replace=False))
                    chosen.extend(int(x) for x in pick)
                    used.update(pick)
    return chosen[:b]


def ppld_delta(pbar, q, K):
    """δ(x): |p-q| on R+/N; 2 min(p,1-p) on U? (PLAN_v6.0 §7.7)."""
    pbar = np.asarray(pbar, float)
    q = np.asarray(q, float)
    d = np.empty_like(pbar, float)
    for i, k in enumerate(K):
        if k in ("R+", "N"):
            d[i] = abs(pbar[i] - q[i])
        else:
            d[i] = 2.0 * min(pbar[i], 1.0 - pbar[i])
    return d


def select_ppld(rng, pbar, q, K, labels, A_mask, b):
    """Greedy PPLD: after each pick decrement n_g and recompute f_h."""
    chosen = []
    A = A_mask.copy()
    n_strat = {int(g): int((~A & (labels == g)).sum()) for g in np.unique(labels)}
    for _ in range(b):
        total = sum(n_strat.values())
        if total <= 0:
            break
        d = ppld_delta(pbar, q, K)
        f = np.array([n_strat.get(int(labels[i]), 0) / total for i in range(len(A))], float)
        s = d * f
        s = np.where(~A, s, -np.inf)
        mx = np.max(s)
        if not np.isfinite(mx):
            break
        cand = np.where(np.isclose(s, mx) & ~A)[0]
        i = int(rng.choice(cand)) if len(cand) else int(np.argmax(s))
        chosen.append(i)
        A[i] = True
        g = int(labels[i])
        n_strat[g] = max(0, n_strat[g] - 1)
    return chosen
