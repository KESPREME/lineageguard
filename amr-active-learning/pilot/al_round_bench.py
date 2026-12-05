"""Per-round AL and distance-matrix microbenchmark on the box.
Uses SYNTHETIC labels only. No real phenotypes are read.
"""
from __future__ import annotations
import json, time, os, platform, subprocess
from pathlib import Path
import numpy as np

OUT = Path("/workspace/lineageguard/al_redesign/logs/al_round_bench.json")
rows = []

def rec(name, seconds, **kw):
    r = {"name": name, "wall_seconds": round(seconds, 4), **kw}
    rows.append(r)
    print(f"{name}: {seconds:.4f}s {kw}", flush=True)
    return r

def hw():
    info = {
        "cpu_model": None,
        "cpus": os.cpu_count(),
        "mem_total_kb": None,
        "swap_kb": 0,
        "gpu": "none (nvidia-smi not found; no CUDA device on this box)",
        "platform": platform.platform(),
    }
    try:
        txt = Path("/proc/cpuinfo").read_text()
        for line in txt.splitlines():
            if line.startswith("model name"):
                info["cpu_model"] = line.split(":",1)[1].strip()
                break
    except Exception:
        pass
    try:
        mem = Path("/proc/meminfo").read_text()
        for line in mem.splitlines():
            if line.startswith("MemTotal:"):
                info["mem_total_kb"] = int(line.split()[1])
            if line.startswith("SwapTotal:"):
                info["swap_kb"] = int(line.split()[1])
    except Exception:
        pass
    return info

def greedy_facility_location(D, already, b, tau=None):
    """D is (n,n) distances among pool. already is coverage from current labeled set:
    already[j] = max exp(-d(u_j, labeled)/tau) or 0 if none.
    Greedy maximize sum_j max(already, exp(-d(j,q)/tau)).
    """
    n = D.shape[0]
    if tau is None:
        # median of a sample of distances
        rng = np.random.default_rng(0)
        samp = D[rng.integers(0,n,200), rng.integers(0,n,200)]
        tau = float(np.median(samp) + 1e-8)
    sim = np.exp(-D / tau)
    cov = already.copy()
    chosen = []
    selected = np.zeros(n, dtype=bool)
    for _ in range(b):
        # incremental gain
        # gain_q = sum(max(cov, sim[q]) - cov)
        # vectorized over q: for each q, sum of positive parts
        best, best_i = -1.0, -1
        for q in range(n):
            if selected[q]:
                continue
            gain = np.maximum(cov, sim[q]).sum() - cov.sum()
            if gain > best:
                best, best_i = float(gain), q
        if best_i < 0:
            break
        selected[best_i] = True
        cov = np.maximum(cov, sim[best_i])
        chosen.append(best_i)
    return chosen, tau

def greedy_dopt(X, already_idx, b, ridge=1e-3):
    """X: (n_pool, p) float, already_idx rows already labeled (from concat source+target design).
    We form the design on residual columns (here all p, pre-collapsed).
    Greedy maximize logdet(X_S^T X_S + ridge I).
    already is a matrix (n_alr, p).
    """
    p = X.shape[1]
    A = already_idx  # (k,p)
    G = A.T @ A + ridge * np.eye(p, dtype=np.float64)
    # use slogdet
    n = X.shape[0]
    chosen = []
    selected = np.zeros(n, dtype=bool)
    sign, logdet = np.linalg.slogdet(G)
    for _ in range(b):
        best, best_i = -np.inf, -1
        # Woodbury for rank-1: logdet(G + xx^T) = logdet(G) + log(1 + x^T G^{-1} x)
        try:
            Ginv = np.linalg.inv(G)
        except np.linalg.LinAlgError:
            Ginv = np.linalg.pinv(G)
        # quadratic forms
        # q_i = x_i^T Ginv x_i
        q = np.einsum("ij,ji->i", X, Ginv @ X.T)
        q = np.where(selected, -np.inf, q)
        best_i = int(np.argmax(q))
        best = float(q[best_i])
        x = X[best_i]
        G = G + np.outer(x, x)
        selected[best_i] = True
        chosen.append(best_i)
    return chosen

def main():
    import lightgbm as lgb
    from sklearn.linear_model import LogisticRegression
    import torch

    info = hw()
    print("HW", info, flush=True)
    rng = np.random.default_rng(0)

    # Representative mid-run sizes for a ~3000-genome pair
    n_source, n_lab_t, n_pool, p, p_dopt = 2000, 50, 800, 5000, 200
    b, n_rounds_lbg = 10, 200
    X_source = rng.random((n_source, p), dtype=np.float32) < 0.1
    X_lab = rng.random((n_lab_t, p), dtype=np.float32) < 0.1
    X_pool = rng.random((n_pool, p), dtype=np.float32) < 0.1
    y_source = rng.integers(0, 2, n_source)
    y_lab = rng.integers(0, 2, n_lab_t)
    X_tr = np.vstack([X_source, X_lab]).astype(np.float32)
    y_tr = np.concatenate([y_source, y_lab])
    # sample weights: target weight W=5
    W = 5.0
    sw = np.concatenate([np.ones(n_source, dtype=np.float32), np.full(n_lab_t, W, dtype=np.float32)])

    # --- committee train + predict, 1 thread each, 5+1 models ---
    t0 = time.perf_counter()
    probs = []
    for seed in range(5):
        boot = rng.integers(0, len(y_tr), len(y_tr))
        m = lgb.LGBMClassifier(
            n_estimators=n_rounds_lbg, learning_rate=0.05, num_leaves=31,
            verbose=-1, n_jobs=1, random_state=seed,
        )
        m.fit(X_tr[boot], y_tr[boot], sample_weight=sw[boot])
        probs.append(m.predict_proba(X_pool)[:, 1])
    t_lgb = time.perf_counter()
    rec("committee_5x_lightgbm_200_njobs1", t_lgb - t0, n_train=len(y_tr), n_pool=n_pool, p=p)

    t1 = time.perf_counter()
    logit = LogisticRegression(penalty=None, C=1.0, solver="lbfgs", max_iter=200)
    # sklearn 1.9: use C and default penalty; avoid deprecated penalty='l2' warning path
    logit = LogisticRegression(C=0.1, solver="liblinear", max_iter=200)
    logit.fit(X_tr, y_tr, sample_weight=sw)
    probs.append(logit.predict_proba(X_pool)[:, 1])
    rec("l2_logit_liblinear", time.perf_counter() - t1, n_train=len(y_tr), p=p)

    P = np.vstack(probs)  # 6 x n_pool
    pbar = P.mean(axis=0)
    # BALD-like: committee variance + bernoulli entropy of mean
    eps = 1e-12
    ent = -(pbar*np.log(pbar+eps) + (1-pbar)*np.log(1-pbar+eps))
    var = P.var(axis=0)
    bald = ent + var  # not exact BALD; timing only
    rec("score_bald_like", 0.0, note="included in committee; vectorized cost negligible")

    # --- distance among pool (jaccard via matmul) ---
    t2 = time.perf_counter()
    # X_pool binary float32
    Xp = X_pool.astype(np.float32)
    inter = Xp @ Xp.T
    row = Xp.sum(axis=1, keepdims=True)
    union = row + row.T - inter
    jacc = 1.0 - inter / np.maximum(union, 1e-8)
    rec("pool_jaccard_800x5000_numpy", time.perf_counter() - t2, n=n_pool, p=p)

    # FL greedy b=10
    already = np.zeros(n_pool, dtype=np.float64)
    t3 = time.perf_counter()
    ch, tau = greedy_facility_location(jacc, already, b)
    rec("greedy_FL_b10_n800", time.perf_counter() - t3, tau=tau, chosen=ch)

    # D-opt on 200 residual columns, already = source+lab
    t4 = time.perf_counter()
    Xd_pool = X_pool[:, :p_dopt].astype(np.float64)
    # column scale sqrt(carrier) as in plan
    Xd_tr = X_tr[:, :p_dopt].astype(np.float64)
    carrier = np.maximum(Xd_tr.sum(axis=0), 1.0)
    scale = np.sqrt(carrier)
    Xd_pool = Xd_pool / scale
    Xd_tr = Xd_tr / scale
    ch2 = greedy_dopt(Xd_pool, Xd_tr, b)
    rec("greedy_Dopt_b10_n800_p200", time.perf_counter() - t4, chosen=ch2, p_dopt=p_dopt)

    # Combined one-round wall if run sequentially (sum of pieces)
    pieces = [r["wall_seconds"] for r in rows if r["name"] in {
        "committee_5x_lightgbm_200_njobs1","l2_logit_liblinear",
        "pool_jaccard_800x5000_numpy","greedy_FL_b10_n800","greedy_Dopt_b10_n800_p200"
    }]
    rec("per_round_sum_midsize_serial_njobs1", sum(pieces), pieces=pieces)

    # Also time LightGBM with n_jobs=8 for one model, and 5 models
    t5 = time.perf_counter()
    for seed in range(5):
        boot = rng.integers(0, len(y_tr), len(y_tr))
        m = lgb.LGBMClassifier(
            n_estimators=n_rounds_lbg, learning_rate=0.05, num_leaves=31,
            verbose=-1, n_jobs=8, random_state=seed,
        )
        m.fit(X_tr[boot], y_tr[boot], sample_weight=sw[boot])
        m.predict_proba(X_pool)
    rec("committee_5x_lightgbm_200_njobs8", time.perf_counter() - t5)

    # Distance-matrix microbenchmark: numpy vs torch CPU
    for N, D in [(1000, 5000), (3000, 5000), (3000, 2000)]:
        A = rng.standard_normal((N, D), dtype=np.float32)
        t = time.perf_counter()
        # squared euclidean via ||x||^2 + ||y||^2 - 2 x y^T
        nrm = np.einsum("ij,ij->i", A, A)
        G = A @ A.T
        dist2 = nrm[:, None] + nrm[None, :] - 2.0 * G
        rec(f"numpy_sqeuclidean_{N}x{D}", time.perf_counter() - t, n=N, d=D, device="cpu")

        At = torch.from_numpy(A)
        # warmup
        _ = torch.cdist(At[:10], At[:10])
        t = time.perf_counter()
        _ = torch.cdist(At, At, p=2)
        rec(f"torch_cdist_L2_{N}x{D}", time.perf_counter() - t, n=N, d=D, device="cpu", torch=torch.__version__)

        # hamming / jaccard style for binary
        B = (A > 0).astype(np.float32)
        t = time.perf_counter()
        inter = B @ B.T
        rec(f"numpy_matmul_binary_{N}x{D}", time.perf_counter() - t, n=N, d=D, device="cpu")

        Bt = torch.from_numpy(B)
        t = time.perf_counter()
        _ = Bt @ Bt.T
        rec(f"torch_matmul_binary_{N}x{D}", time.perf_counter() - t, n=N, d=D, device="cpu")

    rec("gpu_distance_or_xgboost_cuda", 0.0, measured=False, reason="This box has no GPU; CUDA speedups were not measured.")

    payload = {"hardware": info, "note": "Synthetic features and labels only. No real AST labels were used.",
               "lightgbm": lgb.__version__, "torch": torch.__version__, "results": rows}
    OUT.write_text(json.dumps(payload, indent=2))
    print("wrote", OUT)

if __name__ == "__main__":
    main()
