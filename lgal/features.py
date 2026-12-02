"""Three sparse uint8 feature blocks (PLAN_v5 2.1 item 4; PLAN_v5.1 C5).

(i) protected AMR block (v5.1: proxy keyword columns; v6.0: AMRFinderPlus units, never filtered),
(ii) top-n_pangenome P/A columns and (iii) top-n_snp
core-SNP sites by WEIGHTED chi-square vs label, fit on L0 u A_r only with the learner's sample weights.
Test ids never enter fit (tests/test_disjointness.py).
"""
import re, numpy as np
from .catalogue import AMR_KEYWORDS, _load_anno

def weighted_chi2(X, y, w):
    """sklearn-style chi2 with sample weights: observed = (Y*w)^T X, expected from weighted margins."""
    X = X.astype(np.float32); w = np.asarray(w, np.float64)
    Y = np.vstack([(y == 0), (y == 1)]).astype(np.float64) * w      # (2,n)
    obs = Y @ X                                                       # (2,p)
    fc = (w @ X)[None, :]                                             # (1,p)
    cp = Y.sum(1)[:, None] / w.sum()                                  # (2,1)
    exp = cp * fc
    with np.errstate(divide="ignore", invalid="ignore"):
        c = ((obs - exp) ** 2 / exp).sum(0)
    return np.nan_to_num(c)

class FeatureBuilder:
    def __init__(self, pair, n_pan=2500, n_snp=2500):
        self.pair = pair; self.n_pan = n_pan; self.n_snp = n_snp
        self.use_amr = getattr(pair, "amr", None) is not None
        if self.use_amr:
            # PLAN_v6.0 §3.4: proxy keyword columns are no longer protected.
            self.protected_cols = np.array([], dtype=int)
            self.amr_names = list(getattr(pair, "amr_names", []))
        else:
            anno = _load_anno(getattr(pair, "species", "ecoli")); amr_re = re.compile(AMR_KEYWORDS)
            genes = [g.lower() for g in pair.pan_genes]
            self.protected_cols = np.array([i for i, g in enumerate(genes)
                                            if amr_re.search(g + " " + anno.get(g, ""))], dtype=int)
        self.fitted = False; self.fit_ids_ = None

    def fit(self, fit_idx, w=None):
        pair = self.pair; fit_idx = np.asarray(fit_idx); y = pair.y[fit_idx]
        w = np.ones(len(fit_idx)) if w is None else np.asarray(w, float)
        self.fit_ids_ = set(np.asarray(pair.genome_ids)[fit_idx].tolist())
        Xp = pair.pan[fit_idx]
        mask = np.ones(Xp.shape[1], bool)
        if not self.use_amr:
            mask[self.protected_cols] = False
        cand = np.where(mask)[0]
        if len(np.unique(y)) < 2:
            self.pan_sel = cand[:self.n_pan]; self.snp_sel = np.arange(min(self.n_snp, pair.snp.shape[1]))
        else:
            sc = weighted_chi2(Xp[:, cand], y, w); self.pan_sel = cand[np.argsort(-sc, kind="stable")[:self.n_pan]]
            sc = weighted_chi2(pair.snp[fit_idx], y, w); self.snp_sel = np.argsort(-sc, kind="stable")[:self.n_snp]
        self.fitted = True
        return self

    def selected_ids(self):
        return self.fit_ids_

    def transform(self, idx):
        pair = self.pair
        blocks = []
        if self.use_amr:
            blocks.append(pair.amr[idx])
        elif len(self.protected_cols):
            blocks.append(pair.pan[idx][:, self.protected_cols])
        blocks.append(pair.pan[idx][:, self.pan_sel])
        blocks.append(pair.snp[idx][:, self.snp_sel])
        return np.concatenate(blocks, axis=1).astype(np.float32)

    @property
    def n_features(self):
        n_amr = (self.pair.amr.shape[1] if self.use_amr else len(self.protected_cols))
        return n_amr + len(self.pan_sel) + len(self.snp_sel)
