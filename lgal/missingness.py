"""Annotation missingness caps and eligibility (PLAN_v6.0 §3.1). Uses Yu et al. deposit labels only."""
from __future__ import annotations
import numpy as np

PAIR_CAP = 0.05
CLADE_CAP = 0.10  # locked


def assess_pair(pair, validity, verified, min_r=40, min_s=40, min_n=215):
    """validity: dict genome_id -> bool (valid annotation).
    verified: iterable of verified clade names.
    Denominator = labelled genomes in verified clade_<k> (already the pair's clade_* rows,
    filtered to verified). training/val are not in pair.genome_ids.
    """
    verified = set(verified)
    ids = list(pair.genome_ids)
    clades = list(pair.clades)
    y = np.asarray(pair.y)
    in_ver = np.array([c in verified for c in clades])
    valid = np.array([bool(validity.get(g, False)) for g in ids])
    # pair missingness on verified-clade labelled genomes
    n_den = int(in_ver.sum())
    n_ex = int((in_ver & ~valid).sum())
    pair_frac = (n_ex / n_den) if n_den else 1.0
    pair_ok = pair_frac <= PAIR_CAP

    per_clade = {}
    heldout_eligible = []
    for c in sorted(verified):
        m = np.array([cl == c for cl in clades])
        n = int(m.sum())
        ex = int((m & ~valid).sum())
        inc = m & valid
        n_inc = int(inc.sum())
        frac = (ex / n) if n else 1.0
        over = frac > CLADE_CAP
        R_inc = int(y[inc].sum()) if n_inc else 0
        S_inc = n_inc - R_inc
        R_ex = int(y[m & ~valid].sum()) if ex else 0
        S_ex = ex - R_ex
        c3 = (not over) and (R_inc >= min_r) and (S_inc >= min_s) and (n_inc >= min_n)
        rec = dict(n_labelled=n, n_excluded=ex, n_included=n_inc, frac_excluded=frac,
                   over_cap=over, R_included=R_inc, S_included=S_inc,
                   R_excluded=R_ex, S_excluded=S_ex, c3_eligible=c3)
        per_clade[c] = rec
        if c3:
            heldout_eligible.append(c)
    # L0 clades: all verified, including over-cap, but only valid genomes are kept in the pair later
    l0_clades = [c for c in sorted(verified)]
    return dict(n_denominator=n_den, n_excluded=n_ex, pair_frac=pair_frac, pair_ok=pair_ok,
                per_clade=per_clade, heldout_eligible=heldout_eligible, l0_clades=l0_clades,
                n_heldout_eligible=len(heldout_eligible),
                screenable=bool(pair_ok and len(heldout_eligible) >= 2))


def evaluation_clades(pair, heldout_eligible, k=3):
    """The 3 largest eligible verified clades (or 2 if only 2). Size = included n."""
    sizes = []
    counts = pair.clade_counts()
    for c in heldout_eligible:
        sizes.append((c, counts[c]["n"]))
    sizes.sort(key=lambda x: (-x[1], x[0]))
    n = min(k, len(sizes))
    if n < 2:
        return [c for c, _ in sizes]
    return [c for c, _ in sizes[:n]]


def subset_pair(pair, keep_ids):
    """Return a shallow-copied PairData-like object restricted to keep_ids (valid genomes)."""
    keep = set(keep_ids)
    mask = np.array([g in keep for g in pair.genome_ids])
    out = pair  # mutate a copy
    import copy
    out = copy.copy(pair)
    idx = np.where(mask)[0]
    out.genome_ids = [pair.genome_ids[i] for i in idx]
    out.clades = [pair.clades[i] for i in idx]
    out.y = pair.y[idx]
    out.pan = pair.pan[idx]
    out.snp = pair.snp[idx]
    out.df = pair.df.iloc[idx].reset_index(drop=True)
    if getattr(pair, "amr", None) is not None:
        out.amr = pair.amr[idx]
    if getattr(pair, "catK", None) is not None:
        out.catK = pair.catK[idx]
        out.catq = pair.catq[idx]
        out.catc = pair.catc[idx]
    return out
