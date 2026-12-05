"""PLAN_v5.1 section 3: data verification + source-LOCO headroom screen on K. pneumoniae and S. aureus.
Checkpoints after every pair to pilot_v51/screen_v51.json."""
import json, time, os, numpy as np
from lgal.config import DEFAULT as cfg, PILOT_SEEDS
from lgal.data import PairData, list_drugs
from lgal.screen import screen_pair
from lgal.catalogue import three_state

OUT = "/workspace/lineageguard/al_redesign/pilot_v51"
def jd(o):
    return o.item() if isinstance(o, np.generic) else str(o)

def main():
    path = f"{OUT}/screen_v51.json"
    done = json.load(open(path)) if os.path.exists(path) else {"pairs": {}}
    for sp in ("kp", "sa"):
        for drug in list_drugs(sp):
            key = f"{sp}:{drug}"
            if key in done["pairs"] and "screen" in done["pairs"][key]:
                continue
            t = time.time(); pair = PairData(drug, sp)
            ver = pair.verify_clades()
            verified = [c for c, v in ver.items() if v["verified"]]
            elig = pair.clade_list(min_n=cfg.min_clade_n, verified=ver)
            K, cm = three_state(pair, drug)
            rec = dict(species=sp, drug=drug, raw_counts_by_split=pair.raw_counts,
                       n_labelled_clade_rows=int(len(pair.y)), n_dropped_nofeat=pair.n_dropped_nofeat,
                       clade_counts=pair.clade_counts(), audit_table_non_clade=pair.audit_table(),
                       clade_verification=ver, verified_clades=verified, eligible_clades=elig,
                       catalogue_proxy=cm)
            if len(elig) < 2:
                rec["screen"] = dict(eligible=False, reason=f"{len(elig)} eligible verified clades (<2)")
            else:
                rec["screen"] = screen_pair(pair, cfg, seed=PILOT_SEEDS[0], clades=elig, verified_clades=verified)
            rec["wall_s"] = time.time() - t
            done["pairs"][key] = rec
            s = rec["screen"]
            print(f"{key}: elig={elig} " + (f"zsAUROC={s['med_zs_auroc']:.3f} zsNAUPRC={s['med_zs_nauprc']:.3f} "
                  f"gap_within={s['med_oracle_gap']:.3f} aug_gap={s['med_aug_gap']:.3f} pass={s['passes_screen_v51']}"
                  if s.get("eligible") else s.get("reason", "not eligible")) + f" ({rec['wall_s']:.0f}s)", flush=True)
            json.dump(done, open(path, "w"), indent=1, default=jd)
    # pilot pair selection (PLAN_v5.1 section 3 item 3)
    sel = []
    for sp in ("kp", "sa"):
        p = [r for k, r in done["pairs"].items() if r["species"] == sp and r["screen"].get("passes_screen_v51")]
        p.sort(key=lambda r: (-r["screen"]["med_aug_gap"], -r["n_labelled_clade_rows"]))
        sel += [f"{r['species']}:{r['drug']}" for r in p[:2]]
    done["pilot_pairs"] = sel
    json.dump(done, open(path, "w"), indent=1, default=jd)
    print("PILOT_PAIRS", sel); print("SCREEN_DONE", flush=True)

if __name__ == "__main__":
    main()
