"""v6.0 headroom screen (PLAN_v6.0 §5): inner split of the pool only; T' never scored."""
from __future__ import annotations
import numpy as np
from .features import FeatureBuilder
from .committee import Committee, target_weights
from .split import grouped_split
from .seeds import split_seed, inner_split_seed
from . import metrics as M


def screen_pair_v6(pair, cfg, seeds, clades, verified_clades, source_clades=None):
    """clades: exact evaluation clades (3 largest eligible, or 2).
    source_clades: L0 = other verified clades (including over-cap), default all verified except held-out.
    seeds: the 5 screen seeds.
    """
    idx_all = np.arange(len(pair.y))
    verified_clades = list(verified_clades)
    per_seed = []
    rows = []
    for s in seeds:
        clade_rows = []
        for c in clades:
            others = source_clades if source_clades is not None else [x for x in verified_clades if x != c]
            others = [x for x in others if x != c]
            src_idx = idx_all[pair.mask(others)]
            held_idx = idx_all[pair.mask([c])]
            if len(src_idx) == 0 or len(np.unique(pair.y[src_idx])) < 2 or len(held_idx) < 20:
                continue
            os = split_seed(pair.species, pair.drug, c, s)
            ins = inner_split_seed(pair.species, pair.drug, c, s)
            pool_rel, test_rel, sinfo_o = grouped_split(
                pair.snp[held_idx], cfg.test_frac, os, y=pair.y[held_idx], return_info=True)
            pool_idx = held_idx[pool_rel]
            test_idx = held_idx[test_rel]  # T'(s): NEVER scored or used
            # Inner split on U' only; clusters recomputed within U'
            if len(pool_idx) < 20 or len(np.unique(pair.y[pool_idx])) < 2:
                continue
            ia_rel, ib_rel, sinfo_i = grouped_split(
                pair.snp[pool_idx], cfg.test_frac, ins, y=pair.y[pool_idx], return_info=True)
            Ua = pool_idx[ia_rel]; Ub = pool_idx[ib_rel]
            yb = pair.y[Ub]
            if len(Ub) < 10 or len(np.unique(yb)) < 2 or len(Ua) < cfg.batch:
                continue
            # zero-shot: fit L0, score U'_b
            fb = FeatureBuilder(pair, cfg.n_pangenome, cfg.n_snp).fit(src_idx)
            com = Committee(cfg, s).fit(fb.transform(src_idx), pair.y[src_idx],
                                        np.zeros(len(src_idx), bool))
            p0 = com.pbar(fb.transform(Ub))
            zs_auroc = M.auroc(yb, p0); zs_napr = M.nauprc(yb, p0)
            # within-clade oracle U'_a -> U'_b (reported, not gated)
            fb2 = FeatureBuilder(pair, cfg.n_pangenome, cfg.n_snp).fit(Ua)
            com2 = Committee(cfg, s).fit(fb2.transform(Ua), pair.y[Ua], np.zeros(len(Ua), bool))
            or_napr = M.nauprc(yb, com2.pbar(fb2.transform(Ub)))
            # augmented: L0 u U'_a, U'_a weighted as target, χ² refit, score U'_b
            aug_idx = np.concatenate([src_idx, Ua])
            is_t = np.concatenate([np.zeros(len(src_idx), bool), np.ones(len(Ua), bool)])
            fb3 = FeatureBuilder(pair, cfg.n_pangenome, cfg.n_snp).fit(
                aug_idx, target_weights(len(src_idx), is_t, cfg))
            com3 = Committee(cfg, s).fit(fb3.transform(aug_idx), pair.y[aug_idx], is_t)
            p3 = com3.pbar(fb3.transform(Ub))
            aug_napr = M.nauprc(yb, p3)
            row = dict(clade=c, seed=int(s), n_source=int(len(src_idx)), n_Ua=int(len(Ua)),
                       n_Ub=int(len(Ub)), n_T=int(len(test_idx)),
                       prev_Ub=float(yb.mean()), prev_U=float(pair.y[pool_idx].mean()),
                       split_outer=sinfo_o, split_inner=sinfo_i,
                       zs_auroc=zs_auroc, zs_nauprc=zs_napr, oracle_nauprc=or_napr,
                       aug_oracle_nauprc=aug_napr, aug_auroc=M.auroc(yb, p3),
                       oracle_gap=or_napr - zs_napr, aug_gap=aug_napr - zs_napr,
                       outer_fallback=not sinfo_o.get("constrained_ok", True),
                       inner_fallback=not sinfo_i.get("constrained_ok", True))
            clade_rows.append(row)
            rows.append(row)
        if not clade_rows:
            continue
        med = lambda k: float(np.nanmedian([r[k] for r in clade_rows]))
        per_seed.append(dict(seed=int(s), n_clades=len(clade_rows),
                             med_zs_auroc=med("zs_auroc"), med_zs_nauprc=med("zs_nauprc"),
                             med_oracle_gap=med("oracle_gap"), med_aug_gap=med("aug_gap"),
                             n_outer_fallback=int(sum(r["outer_fallback"] for r in clade_rows)),
                             n_inner_fallback=int(sum(r["inner_fallback"] for r in clade_rows))))
    if not per_seed:
        return dict(drug=pair.drug, species=pair.species, eligible=False, rows=[], seeds=[],
                    reason="no screenable inner splits")
    med5 = lambda k: float(np.nanmedian([r[k] for r in per_seed]))
    res = dict(drug=pair.drug, species=pair.species, eligible=True, n_seeds=len(per_seed),
               clades=list(clades), rows=rows, seeds=per_seed,
               med_zs_auroc=med5("med_zs_auroc"), med_zs_nauprc=med5("med_zs_nauprc"),
               med_oracle_gap=med5("med_oracle_gap"), med_aug_gap=med5("med_aug_gap"),
               n_outer_fallback=int(sum(r["n_outer_fallback"] for r in per_seed)),
               n_inner_fallback=int(sum(r["n_inner_fallback"] for r in per_seed)),
               n_labelled=int(len(pair.y)))
    res["pass_auroc"] = cfg.auroc_lo <= res["med_zs_auroc"] <= cfg.auroc_hi
    res["pass_nauprc"] = cfg.napr_lo <= res["med_zs_nauprc"] <= cfg.napr_hi
    res["pass_aug_gap"] = res["med_aug_gap"] >= cfg.aug_gap_min
    res["passes_screen_v60"] = bool(res["pass_auroc"] and res["pass_nauprc"] and res["pass_aug_gap"])
    return res
