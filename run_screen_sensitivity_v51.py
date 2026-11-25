"""DESCRIPTIVE ONLY (not a gate): repeat the locked v5.1 screen with other pilot seeds to show how
much the single-seed (seed 11) screen moves. The locked gate outcome (seed 11) cannot be changed by this."""
import json, sys, os, numpy as np
from lgal.config import DEFAULT as cfg
from lgal.data import PairData
from lgal.screen import screen_pair
OUT = "/workspace/lineageguard/al_redesign/pilot_v51"
seed = int(sys.argv[1]); path = f"{OUT}/screen_sensitivity_seed{seed}.json"
scr = json.load(open(f"{OUT}/screen_v51.json"))["pairs"]
res = json.load(open(path)) if os.path.exists(path) else {}
for key, r in scr.items():
    if key in res or not r["screen"].get("eligible"): continue
    sp, drug = key.split(":"); pair = PairData(drug, sp)
    s = screen_pair(pair, cfg, seed=seed, clades=r["eligible_clades"], verified_clades=r["verified_clades"])
    res[key] = {k: s[k] for k in ("med_zs_auroc", "med_zs_nauprc", "med_oracle_gap", "med_aug_gap", "passes_screen_v51")}
    print(seed, key, res[key], flush=True)
    json.dump(res, open(path, "w"), indent=1, default=lambda o: o.item() if isinstance(o, np.generic) else str(o))
print("SENS_DONE", seed, flush=True)
