"""Days 1-2 source-LOCO headroom screen (PLAN_v5 section 5.1 step 3-4).

Only E. coli has a local pangenome+SNP cache, so candidate PAIRS are E. coli drug
pairs: ciprofloxacin (fluoroquinolone) plus non-fluoroquinolone candidates. The pilot
pair is the highest-headroom pair passing AUROC in [0.58,0.88] and oracle gap >= 0.10
(PLAN_v5 section 5.1 step 4). E. coli-ciprofloxacin is NOT fixed as the pilot pair; if
it sits at a zero-shot ceiling it is dropped (PLAN_v5 section 3 / 5.1).
"""
import json, time, numpy as np
from lgal.config import DEFAULT as cfg, PILOT_SEEDS
from lgal.data import PairData
from lgal.screen import screen_pair

CANDIDATES = ["ciprofloxacin", "trimethoprim", "tobramycin",
              "ceftazidime", "ampicillin", "amoxicillin_clavulanic_acid", "cefotaxime"]
OUT = "/workspace/lineageguard/al_redesign/pilot_v5/screen_results.json"

def main():
    results = []
    for drug in CANDIDATES:
        t = time.time()
        try:
            pair = PairData(drug)
        except Exception as e:
            print(f"{drug}: load failed {e}", flush=True); continue
        clades = pair.clade_list(min_n=cfg.min_pool)
        if len(clades) < 2:
            print(f"{drug}: only {len(clades)} eligible clades -> skip", flush=True)
            results.append(dict(drug=drug, eligible=False, n_clades=len(clades),
                                reason="fewer than 2 eligible source clades"))
            continue
        r = screen_pair(pair, cfg, seed=PILOT_SEEDS[0])
        r["n_labeled"] = int(len(pair.y))
        r["prevalence"] = float(pair.y.mean())
        r["n_dropped_I_or_nofeat"] = int(pair.n_dropped_nofeat)
        results.append(r)
        print(f"{drug}: clades={r.get('n_clades')} "
              f"zsAUROC={r.get('med_zs_auroc'):.3f} zsNAUPRC={r.get('med_zs_nauprc'):.3f} "
              f"gap={r.get('med_oracle_gap'):.3f} aug_gap={r.get('med_aug_gap'):.3f} "
              f"passAUROC={r.get('pass_auroc')} passNAUPRC={r.get('pass_nauprc')} "
              f"passes={r.get('passes_screen')} ({time.time()-t:.0f}s)", flush=True)
        json.dump(results, open(OUT, "w"), indent=1)
    # pick pilot pair: passing screen, highest oracle gap; prefer non-ciprofloxacin ceiling
    passing = [r for r in results if r.get("passes_screen")]
    windows = [r for r in results if r.get("eligible") and r.get("pass_auroc") and r.get("pass_nauprc")]
    if passing:
        pick = max(passing, key=lambda r: r["med_oracle_gap"]); reason = "highest oracle gap among screen-passing pairs"
        qualified = True
    elif windows:
        pick = max(windows, key=lambda r: r.get("med_aug_gap", -9)); qualified = False
        reason = ("DEMONSTRATION pair: no pair passed the pre-registered headroom gate (oracle gap>=0.10); "
                  "chose the pair inside the transfer-difficulty windows (AUROC in [0.58,0.88], nAUPRC in "
                  "[0.15,0.85]) with the highest augmented (source+target-pool) headroom. AL-signal verdict "
                  "on this pair is advisory, not a qualified go/no-go.")
    else:
        elig = [r for r in results if r.get("eligible")]
        pick = max(elig, key=lambda r: r.get("med_oracle_gap", -9)) if elig else None
        qualified = False; reason = "DEMONSTRATION pair: no pair passed any gate; chose highest oracle gap."
    summary = dict(candidates=CANDIDATES, results=results,
                   pilot_pair=(pick["drug"] if pick else None),
                   pilot_pair_qualified=qualified,
                   pilot_pair_reason=reason)
    json.dump(summary, open(OUT, "w"), indent=1)
    print("\nPILOT PAIR:", summary["pilot_pair"], "-", summary["pilot_pair_reason"], flush=True)
    print("SCREEN_DONE", flush=True)

if __name__ == "__main__":
    main()
