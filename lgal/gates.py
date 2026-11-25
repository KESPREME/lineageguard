"""Pre-declared go / pivot / stop rules (PLAN_v5 section 5.1)."""
import numpy as np
from . import metrics as M

def engineering_gate(peak_rss_gib, max_round_s_per_core, projected_total_h):
    return dict(peak_rss_gib=peak_rss_gib, max_round_s_per_core=max_round_s_per_core,
                projected_total_h=projected_total_h,
                go=(peak_rss_gib <= 2.5 and max_round_s_per_core <= 10 and projected_total_h <= 40))

def learning_curve_gate(random_gain_by_clade, min_gain=0.03):
    """random_gain_by_clade: list of (nAUPRC at B=50 minus B=0) per clade.
    Go (K2): gain >= +0.03 on >= 2 of 3 clades."""
    n_pass = sum(1 for g in random_gain_by_clade if np.isfinite(g) and g >= min_gain)
    return dict(gains=random_gain_by_clade, n_pass=n_pass, n=len(random_gain_by_clade),
                go=n_pass >= 2)

def al_signal_gate(lica_aulc_by_clade, random_aulc_by_clade, typiclust_aulc_by_clade,
                   margin=0.005):
    """Go (K4): LICA beats random by >= +0.005 mean OR on >= 2/3 clades,
    AND LICA at least matches TypiClust-Phylo (mean)."""
    lica = np.array(lica_aulc_by_clade, float); rnd = np.array(random_aulc_by_clade, float)
    typ = np.array(typiclust_aulc_by_clade, float)
    diff = lica - rnd
    mean_beat = np.nanmean(diff) >= margin
    clade_beat = np.sum(diff > 0) >= 2
    matches_typ = np.nanmean(lica - typ) >= -1e-9
    return dict(mean_diff_vs_random=float(np.nanmean(diff)),
                per_clade_diff=diff.tolist(),
                n_clades_beat_random=int(np.sum(diff > 0)),
                mean_diff_vs_typiclust=float(np.nanmean(lica - typ)),
                mean_beat=bool(mean_beat), clade_beat=bool(clade_beat),
                matches_typiclust=bool(matches_typ),
                go=bool((mean_beat or clade_beat) and matches_typ))
