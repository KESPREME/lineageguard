"""Three sparse uint8 feature blocks (PLAN_v5 section 2.1 item 4 / changelog 4).

Block (i)  protected AMR block : pangenome columns annotated as AMR-related; never
           dropped by the global chi-square filter (proxy for the AMRFinderPlus block;
           see catalogue.py note).
Block (ii) top-n_pangenome P/A columns by chi-square vs label, fit on L0 u A_r only.
Block (iii) top-n_snp core-SNP sites by chi-square vs label, fit on L0 u A_r only.

Filters are fit ONLY on the training id set (L0 u A_r). Test ids never enter fit;
enforced by tests/test_disjointness.py.
"""
import numpy as np
from sklearn.feature_selection import chi2
from .catalogue import AMR_KEYWORDS, _load_anno
import re

class FeatureBuilder:
    def __init__(self, pair, n_pan=2500, n_snp=2500):
        self.pair = pair
        self.n_pan = n_pan
        self.n_snp = n_snp
        anno = _load_anno()
        amr_re = re.compile(AMR_KEYWORDS)
        genes = [g.lower() for g in pair.pan_genes]
        self.protected_cols = np.array(
            [i for i, g in enumerate(genes) if amr_re.search(g + " " + anno.get(g, ""))],
            dtype=int)
        self.fitted = False
        self.fit_ids_ = None

    def fit(self, fit_idx):
        """fit_idx: integer row indices of L0 u A_r (training only)."""
        pair = self.pair
        y = pair.y[fit_idx]
        self.fit_ids_ = set(np.asarray(pair.genome_ids)[fit_idx].tolist())
        # Block ii: pangenome chi2 excluding protected
        Xp = pair.pan[fit_idx]
        mask = np.ones(Xp.shape[1], bool); mask[self.protected_cols] = False
        cand = np.where(mask)[0]
        if len(np.unique(y)) < 2:
            self.pan_sel = cand[:self.n_pan]
        else:
            sc, _ = chi2(Xp[:, cand], y)
            sc = np.nan_to_num(sc)
            self.pan_sel = cand[np.argsort(-sc)[:self.n_pan]]
        # Block iii: SNP chi2
        Xs = pair.snp[fit_idx]
        if len(np.unique(y)) < 2:
            self.snp_sel = np.arange(min(self.n_snp, Xs.shape[1]))
        else:
            sc, _ = chi2(Xs, y)
            sc = np.nan_to_num(sc)
            self.snp_sel = np.argsort(-sc)[:self.n_snp]
        self.fitted = True
        return self

    def selected_ids(self):
        """Genome ids used to FIT the selector (for the disjointness test)."""
        return self.fit_ids_

    def transform(self, idx):
        pair = self.pair
        blocks = [pair.pan[idx][:, self.protected_cols],
                  pair.pan[idx][:, self.pan_sel],
                  pair.snp[idx][:, self.snp_sel]]
        return np.concatenate(blocks, axis=1).astype(np.float32)

    @property
    def n_features(self):
        return len(self.protected_cols) + len(self.pan_sel) + len(self.snp_sel)
