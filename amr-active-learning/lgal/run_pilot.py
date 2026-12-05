"""Days 3-10 source-LOCO mini-AL pilot (PLAN_v5 section 5.1).

3 held-out source clades (pseudo-targets), 70/30 split, 5 seeds, batch 10, rounds 0-5.
Arms: B0 source-only, B1 random, B3 margin, B6 TypiClust-Phylo, LICA v5, plus a compact
m0 grid on B1 only. Writes pilot_v5/pilot_results.json. Zero confirmatory target labels.
"""
import json, time, os, resource, numpy as np
from lgal.config import DEFAULT as cfg, PILOT_SEEDS
from lgal.data import PairData
from lgal import alloop, metrics as M
from lgal.features import FeatureBuilder
from lgal.committee import Committee
from lgal.catalogue import three_state
from lgal.split import grouped_split
from lgal import acquire

BASE = "/workspace/lineageguard/al_redesign/pilot_v5"

def peak_rss_gib():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1024 * 1024)

def pick_clades(pair, k=3):
    clades = pair.clade_list(min_n=cfg.min_pool)
    sizes = [(c, int(pair.mask([c]).sum())) for c in clades]
    sizes.sort(key=lambda x: -x[1])
    return [c for c, _ in sizes[:max(k, 0)]], clades

def random_curve(pair, held, sources, seed, m0, fb, catK):
    """Minimal random-arm AL curve for the m0 grid (B1 only)."""
    cfg2 = cfg.__class__(**{**cfg.__dict__}); cfg2.m0 = m0
    idx = np.arange(len(pair.y))
    src_idx = idx[pair.mask(sources)]; held_idx = idx[pair.mask([held])]
    pool_rel, test_rel = grouped_split(pair.snp[held_idx], cfg.test_frac, seed)
    pool_idx = held_idx[pool_rel]; test_idx = held_idx[test_rel]
    if len(test_idx) < 10 or len(np.unique(pair.y[test_idx])) < 2:
        return None
    Xtest = fb.transform(test_idx); ytest = pair.y[test_idx]
    A = np.zeros(len(pool_idx), bool); rng = np.random.default_rng(seed)
    curve = {}
    for rnd in range(cfg.n_rounds + 1):
        acq = pool_idx[A]
        tr = np.concatenate([src_idx, acq])
        ist = np.concatenate([np.zeros(len(src_idx), bool), np.ones(len(acq), bool)])
        com = Committee(cfg2, seed * 131 + rnd).fit(fb.transform(tr), pair.y[tr], ist)
        curve[rnd * cfg.batch] = M.nauprc(ytest, com.pbar(Xtest))
        if rnd < cfg.n_rounds:
            avail = list(np.where(~A)[0])
            for p in acquire.select_random(rng, avail, cfg.batch):
                A[p] = True
    return curve

def main():
    summary = json.load(open(f"{BASE}/screen_results.json"))
    drug = summary["pilot_pair"]
    assert drug, "no pilot pair chosen by screen"
    print(f"PILOT PAIR = {drug}", flush=True)
    pair = PairData(drug)
    clades3, all_clades = pick_clades(pair, 3)
    print(f"pseudo-target clades = {clades3} (all eligible: {all_clades})", flush=True)
    idx = np.arange(len(pair.y))
    catK, catmeta = three_state(pair, drug)

    # single committee-fit timing probe (round runtime proxy; committee uses 5 threads)
    src_all = idx[pair.mask([c for c in clades3[1:]])]
    fb_probe = FeatureBuilder(pair, cfg.n_pangenome, cfg.n_snp).fit(src_all)
    t0 = time.time()
    Committee(cfg, 11).fit(fb_probe.transform(src_all), pair.y[src_all],
                           np.zeros(len(src_all), bool))
    round_wall = time.time() - t0
    print(f"probe committee fit wall = {round_wall:.2f}s", flush=True)

    # ---- m0 grid on B1 random (lock m0; K2) ----
    print("m0 grid (B1 random, 2 seeds/clade)...", flush=True)
    m0_scores = {}
    for m0 in cfg.m0_grid:
        gains = []
        for held in clades3:
            sources = [c for c in clades3 if c != held]
            sidx = idx[pair.mask(sources)]
            fb = FeatureBuilder(pair, cfg.n_pangenome, cfg.n_snp).fit(sidx)
            for seed in PILOT_SEEDS[:2]:
                cur = random_curve(pair, held, sources, seed, m0, fb, catK)
                if cur:
                    gains.append(cur[50] - cur[0])
        m0_scores[m0] = float(np.nanmean(gains)) if gains else float("nan")
        print(f"  m0={m0} mean random gain(B50-B0)={m0_scores[m0]:.4f}", flush=True)
    best_m0 = max(m0_scores, key=lambda k: (m0_scores[k] if np.isfinite(m0_scores[k]) else -9))
    cfg.m0 = best_m0
    print(f"LOCKED m0={best_m0}", flush=True)

    # ---- full pilot: 5 arms x 3 clades x 5 seeds ----
    results = {}   # clade -> seed -> arm -> {B: metrics}
    meta = {}
    t_start = time.time()
    for held in clades3:
        sources = [c for c in clades3 if c != held]
        sidx = idx[pair.mask(sources)]
        fb = FeatureBuilder(pair, cfg.n_pangenome, cfg.n_snp).fit(sidx)
        catpi = alloop._catalogue_pi(catK[sidx] if False else
                                     np.array([catK[i] for i in sidx]), pair.y[sidx])
        results[held] = {}
        for seed in PILOT_SEEDS:
            ts = time.time()
            out = alloop.run_clade(pair, held, sources, cfg, seed, catK, catpi,
                                   fb=fb, snp_sel=fb.snp_sel)
            if out is None:
                continue
            res, m = out
            results[held][str(seed)] = res
            meta[f"{held}:{seed}"] = {**m, "wall_s": time.time() - ts}
            print(f"clade={held} seed={seed} done ({time.time()-ts:.0f}s)", flush=True)
            json.dump(dict(drug=drug, clades=clades3, results=results, meta=meta),
                      open(f"{BASE}/pilot_results.json", "w"))
    total_wall = time.time() - t_start

    out = dict(drug=drug, clades=clades3, all_eligible_clades=all_clades,
               seeds=PILOT_SEEDS, m0_grid=m0_scores, locked_m0=best_m0,
               catalogue_meta=catmeta, probe_round_wall_s=round_wall,
               peak_rss_gib=peak_rss_gib(), total_wall_s=total_wall,
               results=results, meta=meta)
    json.dump(out, open(f"{BASE}/pilot_results.json", "w"), indent=1)
    print(f"PILOT_DONE total_wall={total_wall:.0f}s peak_rss={peak_rss_gib():.2f}GiB", flush=True)

if __name__ == "__main__":
    main()
