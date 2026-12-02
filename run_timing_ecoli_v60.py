"""PLAN_v6.0 §10 item 3: time 1 E. coli clade × 1 seed, all 7 arms, per-round weighted χ² refit.
Shakedown only (v5.1 C1). No Kp or Sa label is read. Seed 3 is unused by screen, eval, or retired lists."""
import json, time, resource, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lgal.config import DEFAULT as cfg
from lgal.data import PairData
from lgal import alloop
from lgal.features import FeatureBuilder
from lgal.seeds import split_seed, assert_eval_rng_distinct
from lgal.metrics import aulc

OUT = "/workspace/lineageguard/al_redesign/v6/timing_ecoli.json"
SEED = 3
DRUG = "ciprofloxacin"

def peak_rss_gib():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1024 * 1024)

def main():
    assert_eval_rng_distinct()
    t0 = time.time()
    pair = PairData(DRUG, "ecoli")
    n = len(pair.y)
    pair.amr = np.zeros((n, 0), dtype=np.uint8)
    pair.amr_names = []
    pair.catK = np.array(["U?"] * n, dtype=object)
    pair.catq = np.zeros(n, float)
    pair.catc = np.zeros(n, dtype=np.int16)
    clades = pair.clade_list(min_n=cfg.min_clade_n)
    assert clades, "no eligible E. coli clades"
    sizes = sorted(((c, pair.clade_counts()[c]["n"]) for c in clades), key=lambda x: -x[1])
    held = sizes[0][0]
    sources = [c for c, _ in sizes if c != held]
    print(f"timing drug={DRUG} held={held} n={sizes[0][1]} sources={sources} seed={SEED}", flush=True)
    src_idx = np.arange(n)[pair.mask(sources)]
    fb = FeatureBuilder(pair, cfg.n_pangenome, cfg.n_snp).fit(src_idx)
    catK = pair.catK
    catq = pair.catq
    catpi = alloop._catalogue_pi(np.array([catK[i] for i in src_idx]), pair.y[src_idx])
    ss = split_seed("ecoli", DRUG, held, SEED)
    ts = time.time()
    out = alloop.run_clade(pair, held, sources, cfg, SEED, catK, catpi,
                           fb=fb, snp_sel=fb.snp_sel, catq=catq, split_seed=ss)
    wall = time.time() - ts
    if out is None:
        raise SystemExit("run_clade returned None")
    res, meta = out
    def _aulc(arm):
        Bs = sorted(B for B in res[arm] if isinstance(B, int))
        return aulc(Bs, [res[arm][B]["nauprc"] for B in Bs])
    aulcs = {arm: _aulc(arm) for arm in res}
    rec = dict(species="ecoli", drug=DRUG, held_clade=held, sources=sources, seed=SEED,
               split_seed=int(ss), wall_s=wall, total_wall_s=time.time() - t0,
               peak_rss_gib=peak_rss_gib(), n_features=fb.n_features,
               aulc=aulcs, meta=meta,
               note="shakedown only; empty AMRFinderPlus block; all K=U?; no Kp/Sa labels read")
    # drop test_ids from saved meta to keep the file small and avoid confusion
    meta_s = {k: v for k, v in meta.items() if k != "test_ids"}
    rec["meta"] = meta_s
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    json.dump(rec, open(OUT, "w"), indent=1)
    print(f"TIMING_DONE wall_s={wall:.1f} total_s={rec['total_wall_s']:.1f} "
          f"rss={rec['peak_rss_gib']:.3f}GiB aulc={aulcs}", flush=True)

if __name__ == "__main__":
    main()
