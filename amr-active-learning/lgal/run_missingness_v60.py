"""PLAN_v6.0 §3.1 missingness caps. Yu et al. deposit labels only; no sealed outer labels."""
import json, os, sys, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lgal.config import DEFAULT as cfg
from lgal.data import PairData
from lgal.catalogue_lists import CANDIDATE_PAIRS
from lgal.amrfinder_parse import annotation_status
from lgal.missingness import assess_pair, PAIR_CAP, CLADE_CAP

OUT = "/workspace/lineageguard/al_redesign/v6/missingness_v60.json"
ASM = "/workspace/lineageguard/al_redesign/pilot_v51/assemblies"

def jd(o):
    return o.item() if isinstance(o, np.generic) else str(o)

def main():
    t0 = time.time()
    rec = dict(pair_cap=PAIR_CAP, clade_cap=CLADE_CAP, pairs={},
               status="development")
    for sp, drug in CANDIDATE_PAIRS:
        key = f"{sp}:{drug}"
        t = time.time()
        pair = PairData(drug, sp)
        ver = pair.verify_clades()
        verified = [c for c, v in ver.items() if v["verified"]]
        valmap = {g: annotation_status(sp, g)["valid"] for g in pair.genome_ids}
        miss = assess_pair(pair, valmap, verified, min_r=40, min_s=40, min_n=cfg.min_clade_n)
        rec["pairs"][key] = dict(n_labelled=int(len(pair.y)), verified=verified,
                                 missingness=miss, wall_s=time.time() - t)
        m = miss
        print(f"{key}: pair_frac={m['pair_frac']:.4f} pair_ok={m['pair_ok']} "
              f"heldout={m['heldout_eligible']} screenable={m['screenable']} "
              f"({rec['pairs'][key]['wall_s']:.0f}s)", flush=True)
    rec["n_screenable"] = sum(1 for p in rec["pairs"].values() if p["missingness"]["screenable"])
    rec["n_over_pair_cap"] = sum(1 for p in rec["pairs"].values() if not p["missingness"]["pair_ok"])
    rec["wall_s"] = time.time() - t0
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    json.dump(rec, open(OUT, "w"), indent=1, default=jd)
    print(f"MISSINGNESS_DONE screenable={rec['n_screenable']}/11 "
          f"over_pair_cap={rec['n_over_pair_cap']} wall_s={rec['wall_s']:.0f}", flush=True)
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
