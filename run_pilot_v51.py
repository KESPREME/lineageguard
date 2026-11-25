"""PLAN_v5.1 section 3 items 3-6: source-LOCO mini-AL pilot on pairs that passed the v5.1 screen.
Usage: python run_pilot_v51.py kp:gentamicin   (checkpoints + resumes per (clade, seed))."""
import json, time, os, sys, resource, numpy as np
from lgal.config import DEFAULT as cfg, PILOT_SEEDS
from lgal.data import PairData
from lgal import alloop
from lgal.features import FeatureBuilder
from lgal.catalogue import three_state
from lgal.split import clusters_of

OUT = "/workspace/lineageguard/al_redesign/pilot_v51"
rss = lambda: resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1024 * 1024)
jd = lambda o: o.item() if isinstance(o, np.generic) else str(o)

def main(key):
    sp, drug = key.split(":")
    scr = json.load(open(f"{OUT}/screen_v51.json"))["pairs"][key]
    assert scr["screen"].get("passes_screen_v51"), "pair did not pass the v5.1 screen"
    pair = PairData(drug, sp)
    verified = scr["verified_clades"]; elig = scr["eligible_clades"]
    cc = pair.clade_counts()
    held_list = sorted(elig, key=lambda c: -cc[c]["n"])[:3]
    path = f"{OUT}/pilot_{sp}_{drug}.json"
    out = json.load(open(path)) if os.path.exists(path) else dict(
        pair=key, clades=held_list, verified_clades=verified, seeds=PILOT_SEEDS, m0=cfg.m0, w_cap=cfg.w_cap,
        gamma=cfg.gamma, results={}, meta={})
    K, cm = three_state(pair, drug); out["catalogue_proxy"] = cm
    idx = np.arange(len(pair.y)); t0 = time.time()
    for held in held_list:
        sources = [c for c in verified if c != held]
        sidx = idx[pair.mask(sources)]
        fb = FeatureBuilder(pair, cfg.n_pangenome, cfg.n_snp).fit(sidx)
        catpi = alloop._catalogue_pi(np.array([K[i] for i in sidx]), pair.y[sidx])
        cl = clusters_of(pair.snp[idx[pair.mask([held])]])
        out["results"].setdefault(held, {})
        for seed in PILOT_SEEDS:
            if str(seed) in out["results"][held]:
                continue
            ts = time.time()
            r = alloop.run_clade(pair, held, sources, cfg, seed, K, catpi, fb=fb, snp_sel=fb.snp_sel, clusters=cl)
            if r is None:
                out["meta"][f"{held}:{seed}"] = dict(skipped=True); continue
            res, m = r
            out["results"][held][str(seed)] = res
            out["meta"][f"{held}:{seed}"] = {**m, "wall_s": time.time() - ts, "peak_rss_gib": rss()}
            json.dump(out, open(path, "w"), default=jd)
            print(f"{key} clade={held} seed={seed} n_pool={m['n_pool']} n_test={m['n_test']} "
                  f"prev_test={m['prev_test']:.3f} split_ok={m['split']['constrained_ok']} ({time.time()-ts:.0f}s)", flush=True)
    out["peak_rss_gib"] = rss(); out["wall_s_this_run"] = time.time() - t0; out["done"] = True
    json.dump(out, open(path, "w"), indent=1, default=jd)
    print(f"PILOT_DONE {key} peak_rss={rss():.2f}GiB", flush=True)

if __name__ == "__main__":
    main(sys.argv[1])
