"""Source-LOCO headroom screen (PLAN_v5 section 3 / section 5.1 Days 1-2 step 3).

For each eligible source clade of a candidate pair, held out one-by-one:
  zero-shot: source-only model (trained on other clades) evaluated on the clade's test
  oracle   : within-clade CV (train on clade pool, test on clade test)
Report median zero-shot AUROC & nAUPRC and median oracle gap. Gates (section 3):
  AUROC in [0.58,0.88], nAUPRC in [0.15,0.85], oracle gap >= 0.10.
Nothing here touches any confirmatory target clade; this is source data only.
"""
import numpy as np
from .features import FeatureBuilder
from .committee import Committee
from . import metrics as M
from .split import grouped_split

def screen_pair(pair, cfg, seed=11, max_clades=4):
    clades = pair.clade_list(min_n=cfg.min_pool)
    rows = []
    idx_all = np.arange(len(pair.y))
    for c in clades[:max_clades]:
        others = [x for x in clades if x != c]
        if not others:
            continue
        src_idx = idx_all[pair.mask(others)]
        held_idx = idx_all[pair.mask([c])]
        pool_rel, test_rel = grouped_split(pair.snp[held_idx], cfg.test_frac, seed)
        pool_idx = held_idx[pool_rel]; test_idx = held_idx[test_rel]
        if len(test_idx) < 10 or len(np.unique(pair.y[test_idx])) < 2:
            continue
        fb = FeatureBuilder(pair, cfg.n_pangenome, cfg.n_snp).fit(src_idx)
        Xtest = fb.transform(test_idx); ytest = pair.y[test_idx]
        # zero-shot source-only
        Xtr = fb.transform(src_idx)
        com = Committee(cfg, seed).fit(Xtr, pair.y[src_idx],
                                       np.zeros(len(src_idx), bool))
        p0 = com.pbar(Xtest)
        zs_auroc = M.auroc(ytest, p0); zs_napr = M.nauprc(ytest, p0)
        # oracle: within-clade CV (train on clade pool, test on clade test)
        fb2 = FeatureBuilder(pair, cfg.n_pangenome, cfg.n_snp).fit(pool_idx)
        com2 = Committee(cfg, seed).fit(fb2.transform(pool_idx), pair.y[pool_idx],
                                        np.zeros(len(pool_idx), bool))
        po = com2.pbar(fb2.transform(test_idx))
        or_napr = M.nauprc(ytest, po)
        # augmented oracle: source + full target pool labelled (fair AL ceiling)
        aug_idx = np.concatenate([src_idx, pool_idx])
        is_t = np.concatenate([np.zeros(len(src_idx), bool), np.ones(len(pool_idx), bool)])
        fb3 = FeatureBuilder(pair, cfg.n_pangenome, cfg.n_snp).fit(aug_idx)
        com3 = Committee(cfg, seed).fit(fb3.transform(aug_idx), pair.y[aug_idx], is_t)
        aug_napr = M.nauprc(ytest, com3.pbar(fb3.transform(test_idx)))
        rows.append(dict(clade=c, n_pool=len(pool_idx), n_test=len(test_idx),
                         prev_test=float(ytest.mean()),
                         zs_auroc=zs_auroc, zs_nauprc=zs_napr,
                         oracle_nauprc=or_napr, aug_oracle_nauprc=aug_napr,
                         oracle_gap=(or_napr - zs_napr) if (np.isfinite(or_napr) and np.isfinite(zs_napr)) else np.nan,
                         aug_gap=(aug_napr - zs_napr) if (np.isfinite(aug_napr) and np.isfinite(zs_napr)) else np.nan))
    if not rows:
        return dict(drug=pair.drug, eligible=False, rows=[])
    med = lambda k: float(np.nanmedian([r[k] for r in rows]))
    res = dict(drug=pair.drug, eligible=True, n_clades=len(rows), rows=rows,
               med_zs_auroc=med("zs_auroc"), med_zs_nauprc=med("zs_nauprc"),
               med_oracle_gap=med("oracle_gap"), med_aug_gap=med("aug_gap"))
    res["pass_auroc"] = cfg.auroc_lo <= res["med_zs_auroc"] <= cfg.auroc_hi
    res["pass_nauprc"] = cfg.napr_lo <= res["med_zs_nauprc"] <= cfg.napr_hi
    res["pass_gap"] = res["med_oracle_gap"] >= cfg.oracle_gap_min
    res["passes_screen"] = res["pass_auroc"] and res["pass_nauprc"] and res["pass_gap"]
    return res
