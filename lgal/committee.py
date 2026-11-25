"""Committee and locked update rule (PLAN_v5 section 2.1 / 2.5).

5 stratified-bootstrap LightGBM members + 1 prior-centred L2-logit.
Locked update family 'joint_weighted': retrain on L0 u A_r with source weight 1 and
target weight W = n_S / m0 (PLAN_v5 section 2.5). EPIG and the uncertainty part of a_j
use ONLY the 5 LightGBM members (section 2.1).
"""
import numpy as np
import lightgbm as lgb
from concurrent.futures import ThreadPoolExecutor
from sklearn.linear_model import LogisticRegression
import warnings
warnings.filterwarnings("ignore")

class Committee:
    def __init__(self, cfg, seed):
        self.cfg = cfg; self.seed = seed
        self.lgbms = []; self.logit = None

    def _lgb_params(self):
        p = self.cfg.lgbm
        return dict(objective="binary", min_child_samples=p.min_child_samples,
                    min_sum_hessian_in_leaf=p.min_sum_hessian_in_leaf,
                    max_depth=p.max_depth, num_leaves=p.num_leaves,
                    colsample_bytree=p.colsample_bytree, reg_lambda=p.reg_lambda,
                    learning_rate=p.learning_rate, n_estimators=p.n_estimators,
                    verbose=-1, n_jobs=1, deterministic=True, force_col_wise=True)

    def fit(self, X, y, is_target):
        """is_target: bool array marking acquired target rows (weight W); source weight 1."""
        n_s = int((~is_target).sum())
        W = n_s / self.cfg.m0 if self.cfg.m0 > 0 else 1.0
        w = np.where(is_target, W, 1.0)
        rng = np.random.default_rng(self.seed)
        src_idx = np.where(~is_target)[0]; tgt_idx = np.where(is_target)[0]
        pos = np.where(y == 1)[0]; neg = np.where(y == 0)[0]
        def _fit_member(m):
            r = np.random.default_rng(self.seed * 1000 + m)
            boot = []  # stratified bootstrap by source/target and class
            for grp in [np.intersect1d(src_idx, pos), np.intersect1d(src_idx, neg),
                        np.intersect1d(tgt_idx, pos), np.intersect1d(tgt_idx, neg)]:
                if len(grp):
                    boot.append(r.choice(grp, size=len(grp), replace=True))
            bi = np.concatenate(boot) if boot else np.arange(len(y))
            clf = lgb.LGBMClassifier(**self._lgb_params(), random_state=self.seed * 1000 + m)
            clf.fit(X[bi], y[bi], sample_weight=w[bi])
            return clf
        with ThreadPoolExecutor(max_workers=self.cfg.n_lgbm) as ex:
            self.lgbms = list(ex.map(_fit_member, range(self.cfg.n_lgbm)))
        # prior-centred L2-logit (contributes to pbar and d(x), not to EPIG)
        self.logit = LogisticRegression(penalty="l2", C=1.0, max_iter=500, solver="liblinear")
        try:
            self.logit.fit(X, y, sample_weight=w)
        except Exception:
            self.logit = None
        return self

    def member_probs(self, X):
        """(n_lgbm, n) P(R) from the 5 LightGBM members only (for EPIG / uncertainty)."""
        return np.vstack([m.predict_proba(X)[:, 1] for m in self.lgbms])

    def pbar(self, X):
        """Mean P(R) over all 6 members (section 2.1)."""
        P = [m.predict_proba(X)[:, 1] for m in self.lgbms]
        if self.logit is not None:
            P.append(self.logit.predict_proba(X)[:, 1])
        return np.mean(P, axis=0)
