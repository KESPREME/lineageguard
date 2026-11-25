"""Source-LOCO headroom screen (PLAN_v5 section 3; PLAN_v5.1 C1).

For each eligible verified clade c (held out one at a time; L0 = all other verified clades):
  zero-shot : v5.1 learner on L0, scored on T'(c)
  oracle    : within-clade only (pool of c -> T'(c)); reported, not a gate
  augmented : v5.1 learner on L0 u U'(c) (pool weighted as target, capped), weighted filter refit
Gate (v5.1): median zero-shot AUROC in [0.58,0.88], nAUPRC in [0.15,0.85], median augmented gap >= 0.10.
"""
import numpy as np
from .features import FeatureBuilder
from .committee import Committee, target_weights
from . import metrics as M
from .split import grouped_split

def screen_pair(pair, cfg, seed=11, clades=None, verified_clades=None, max_clades=4):
    idx_all = np.arange(len(pair.y)); rows = []
    for c in clades[:max_clades]:
        others = [x for x in verified_clades if x != c]
        src_idx = idx_all[pair.mask(others)]; held_idx = idx_all[pair.mask([c])]
        if len(src_idx) == 0 or len(np.unique(pair.y[src_idx])) < 2:
            continue
        pool_rel, test_rel, sinfo = grouped_split(pair.snp[held_idx], cfg.test_frac, seed,
                                                  y=pair.y[held_idx], return_info=True)
        pool_idx = held_idx[pool_rel]; test_idx = held_idx[test_rel]
        ytest = pair.y[test_idx]
        if len(test_idx) < 10 or len(np.unique(ytest)) < 2:
            continue
        fb = FeatureBuilder(pair, cfg.n_pangenome, cfg.n_snp).fit(src_idx)
        com = Committee(cfg, seed).fit(fb.transform(src_idx), pair.y[src_idx], np.zeros(len(src_idx), bool))
        p0 = com.pbar(fb.transform(test_idx))
        zs_auroc = M.auroc(ytest, p0); zs_napr = M.nauprc(ytest, p0)
        fb2 = FeatureBuilder(pair, cfg.n_pangenome, cfg.n_snp).fit(pool_idx)
        com2 = Committee(cfg, seed).fit(fb2.transform(pool_idx), pair.y[pool_idx], np.zeros(len(pool_idx), bool))
        or_napr = M.nauprc(ytest, com2.pbar(fb2.transform(test_idx)))
        aug_idx = np.concatenate([src_idx, pool_idx])
        is_t = np.concatenate([np.zeros(len(src_idx), bool), np.ones(len(pool_idx), bool)])
        fb3 = FeatureBuilder(pair, cfg.n_pangenome, cfg.n_snp).fit(aug_idx, target_weights(len(src_idx), is_t, cfg))
        com3 = Committee(cfg, seed).fit(fb3.transform(aug_idx), pair.y[aug_idx], is_t)
        p3 = com3.pbar(fb3.transform(test_idx))
        aug_napr = M.nauprc(ytest, p3)
        rows.append(dict(clade=c, n_source=int(len(src_idx)), n_pool=int(len(pool_idx)), n_test=int(len(test_idx)),
                         prev_test=float(ytest.mean()), prev_clade=float(pair.y[held_idx].mean()), split=sinfo,
                         zs_auroc=zs_auroc, zs_nauprc=zs_napr, oracle_nauprc=or_napr,
                         aug_oracle_nauprc=aug_napr, aug_auroc=M.auroc(ytest, p3),
                         oracle_gap=or_napr - zs_napr, aug_gap=aug_napr - zs_napr))
    if not rows:
        return dict(drug=pair.drug, species=pair.species, eligible=False, rows=[])
    med = lambda k: float(np.nanmedian([r[k] for r in rows]))
    res = dict(drug=pair.drug, species=pair.species, eligible=True, n_clades=len(rows), rows=rows,
               med_zs_auroc=med("zs_auroc"), med_zs_nauprc=med("zs_nauprc"),
               med_oracle_gap=med("oracle_gap"), med_aug_gap=med("aug_gap"))
    res["pass_auroc"] = cfg.auroc_lo <= res["med_zs_auroc"] <= cfg.auroc_hi
    res["pass_nauprc"] = cfg.napr_lo <= res["med_zs_nauprc"] <= cfg.napr_hi
    res["pass_aug_gap"] = res["med_aug_gap"] >= cfg.aug_gap_min
    res["passes_screen_v51"] = bool(res["pass_auroc"] and res["pass_nauprc"] and res["pass_aug_gap"])
    return res
