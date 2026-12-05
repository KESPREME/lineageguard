"""PLAN_v6.0 §5 headroom screen only. Seeds 101,103,107,109,113. No 60-seed evaluation.
Development study, status fixed in advance (§0). Yu et al. labels only; no sealed outer labels."""
import json, time, os, sys, resource
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lgal.config import DEFAULT as cfg, V6_SCREEN_SEEDS, V6_MAX_EVAL_PAIRS, V6_MIN_PASS_PAIRS
from lgal.data import PairData, attach_amr
from lgal.catalogue_lists import CANDIDATE_PAIRS
from lgal.species_amr import build_species_amr
from lgal.amrfinder_parse import annotation_status
from lgal.missingness import assess_pair, evaluation_clades, subset_pair
from lgal.screen_v6 import screen_pair_v6
from lgal.seeds import assert_eval_rng_distinct

OUT = "/workspace/lineageguard/al_redesign/v6/screen_v60.json"
IDDIR = "/workspace/lineageguard/al_redesign/pilot_v51/assemblies"

def jd(o):
    return o.item() if isinstance(o, np.generic) else str(o)

def all_ids(sp):
    return [l.strip() for l in open(f"{IDDIR}/{sp}_ids.txt") if l.strip()]

def main():
    assert_eval_rng_distinct()
    t_all = time.time()
    done = json.load(open(OUT)) if os.path.exists(OUT) else {"pairs": {}, "status": "development"}
    # species packs (vocabulary from all valid TSVs of the species)
    packs = {}
    validity = {}
    for sp in ("kp", "sa"):
        ids = all_ids(sp)
        # include every id (missing TSV => invalid) so missingness denominators work
        # also include any extra TSV ids for vocabulary
        tsv_extra = []
        from lgal.amrfinder_parse import TSVDIR
        have = {p.name[len(sp)+1:-4] for p in TSVDIR.glob(f"{sp}_*.tsv")}
        genome_ids = list(dict.fromkeys(ids + sorted(have)))
        print(f"building {sp} AMR pack n={len(genome_ids)} ...", flush=True)
        packs[sp] = build_species_amr(sp, genome_ids)
        validity[sp] = {g: packs[sp]["status"][g]["valid"] for g in packs[sp]["genome_ids"]}
        print(f"  valid={int(packs[sp]['valid'].sum())} features={len(packs[sp]['names'])}", flush=True)

    for sp, drug in CANDIDATE_PAIRS:
        key = f"{sp}:{drug}"
        if key in done.get("pairs", {}) and "screen" in done["pairs"][key]:
            continue
        t = time.time()
        pair = PairData(drug, sp)
        ver = pair.verify_clades()
        verified = [c for c, v in ver.items() if v["verified"]]
        valmap = {g: validity[sp].get(g, False) for g in pair.genome_ids}
        miss = assess_pair(pair, valmap, verified, min_r=40, min_s=40, min_n=cfg.min_clade_n)
        rec = dict(species=sp, drug=drug, raw_counts_by_split=pair.raw_counts,
                   n_labelled_clade_rows=int(len(pair.y)), n_dropped_nofeat=pair.n_dropped_nofeat,
                   clade_counts_before=pair.clade_counts(), audit_table_non_clade=pair.audit_table(),
                   clade_verification=ver, verified_clades=verified, missingness=miss)
        if not miss["screenable"]:
            rec["screen"] = dict(eligible=False,
                                 reason=("pair missingness cap exceeded" if not miss["pair_ok"]
                                         else f"{miss['n_heldout_eligible']} held-out-eligible clades (<2)"))
            rec["wall_s"] = time.time() - t
            done.setdefault("pairs", {})[key] = rec
            print(f"{key}: NOT SCREENED {rec['screen']['reason']} ({rec['wall_s']:.0f}s)", flush=True)
            json.dump(done, open(OUT, "w"), indent=1, default=jd)
            continue
        # keep valid genomes only (over-cap clades retained in L0 via their valid genomes)
        keep = [g for g, ok in valmap.items() if ok]
        pair = subset_pair(pair, keep)
        attach_amr(pair, packs[sp], drug)
        # re-verify on included genomes
        ver2 = pair.verify_clades()
        rec["clade_verification_after"] = ver2
        rec["clade_counts_after"] = pair.clade_counts()
        # held-out eligible among those still verified and still C3 on included genomes
        held = []
        for c in miss["heldout_eligible"]:
            if ver2.get(c, {}).get("verified") and c in pair.clade_list(min_n=cfg.min_clade_n, verified=ver2):
                held.append(c)
        ev = evaluation_clades(pair, held, k=3)
        rec["heldout_eligible_after"] = held
        rec["evaluation_clades"] = ev
        if len(ev) < 2:
            rec["screen"] = dict(eligible=False, reason=f"{len(ev)} evaluation clades after re-check (<2)")
        else:
            l0 = [c for c in verified if c in set(pair.clades)]  # all verified present after filter
            rec["screen"] = screen_pair_v6(pair, cfg, V6_SCREEN_SEEDS, ev, l0, source_clades=l0)
        rec["wall_s"] = time.time() - t
        done.setdefault("pairs", {})[key] = rec
        s = rec["screen"]
        if s.get("eligible") and "med_zs_auroc" in s:
            print(f"{key}: clades={ev} zsAUROC={s['med_zs_auroc']:.3f} zsNAUPRC={s['med_zs_nauprc']:.3f} "
                  f"aug_gap={s['med_aug_gap']:.3f} pass={s['passes_screen_v60']} ({rec['wall_s']:.0f}s)",
                  flush=True)
        else:
            print(f"{key}: {s.get('reason','not eligible')} ({rec['wall_s']:.0f}s)", flush=True)
        json.dump(done, open(OUT, "w"), indent=1, default=jd)

    passing = [r for r in done["pairs"].values() if r.get("screen", {}).get("passes_screen_v60")]
    passing.sort(key=lambda r: (-r["screen"]["med_aug_gap"], -r["screen"].get("n_labelled", r["n_labelled_clade_rows"])))
    selected = [f"{r['species']}:{r['drug']}" for r in passing[:V6_MAX_EVAL_PAIRS]]
    n_pass = len(passing)
    if n_pass < V6_MIN_PASS_PAIRS:
        done["outcome"] = "closed_null"
        done["reason"] = f"{n_pass} pairs passed (< {V6_MIN_PASS_PAIRS}); no AL evaluation is run"
        done["evaluation_pairs"] = []
    else:
        done["outcome"] = "proceed_to_evaluation"
        done["evaluation_pairs"] = selected
        done["reason"] = f"{n_pass} pairs passed; cap {V6_MAX_EVAL_PAIRS}: {selected}"
    done["n_pass"] = n_pass
    done["status"] = "development"
    done["total_wall_s"] = time.time() - t_all
    done["peak_rss_gib"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1024 * 1024)
    json.dump(done, open(OUT, "w"), indent=1, default=jd)
    print("OUTCOME", done["outcome"], done["reason"], flush=True)
    print("SCREEN_DONE", flush=True)

if __name__ == "__main__":
    main()
