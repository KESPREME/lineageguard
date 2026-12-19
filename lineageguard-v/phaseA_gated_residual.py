import warnings
warnings.filterwarnings('ignore')

import json, math
import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist
from scipy.special import expit, logit
from scipy.optimize import minimize
from sklearn.model_selection import StratifiedGroupKFold, LeaveOneGroupOut
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score, average_precision_score, brier_score_loss, roc_curve
import lightgbm as lgb
from Bio.Align import substitution_matrices

# ==============================================================================
# 100% BLIND WHO v2 EVALUATION OF EVIDENCE-GATED RESIDUAL LINEAGEGUARD-V
# ZERO WHO v3 R/S LABELS, ZERO EVAL 1B PHENOTYPES, ZERO SEALED OUTER LABELS
# ==============================================================================

HYDRO = {'I':4.5,'V':4.2,'L':3.8,'F':2.8,'C':2.5,'M':1.9,'A':1.8,'G':-0.4,'T':-0.7,'S':-0.8,
         'W':-0.9,'Y':-1.3,'P':-1.6,'H':-3.2,'E':-3.5,'Q':-3.5,'D':-3.5,'N':-3.5,'K':-3.9,'R':-4.5}
VOL = {'G':60.1,'A':88.6,'S':89.0,'C':108.5,'D':111.1,'P':112.7,'N':114.1,'T':116.1,'E':138.4,'V':140.0,
       'Q':143.8,'H':153.2,'M':162.9,'I':166.7,'L':166.7,'K':168.6,'R':173.4,'F':189.9,'Y':193.6,'W':227.8}
CHARGE = {a: 0.0 for a in HYDRO}
CHARGE.update({'K': 1.0, 'R': 1.0, 'H': 0.1, 'D': -1.0, 'E': -1.0})
B62 = substitution_matrices.load("BLOSUM62")

v2 = pd.read_parquet('/workspace/lineageguard/lineageguard_v/who_v2_with_esm2.parquet')
pdb = pd.read_parquet('/workspace/lineageguard/lineageguard_v/pdb_features_all48.parquet')
phylo_df = pd.read_parquet('/workspace/lineageguard/lineageguard_v/phylo_features_all48.parquet')

M_PRIOR = 5.0
M0_SHRINK = 5.0
EPS_P = 1e-4

# Recompute exact global unlabeled prior from phylo_features_all48.parquet
glob_f_unm = float(phylo_df['n_hetero_unmixed'].sum() / max(phylo_df['N_v_unmixed'].sum(), 1))
sing = phylo_df[phylo_df['N_v'] == 1]
sing_dkl_med = float(sing['D_KL'].median()) if len(sing) else 3.8

df = v2.merge(
    pdb[['GENE', 'POS', 'pLDDT', 'RSA', 'contact_8A', 'CA_x', 'CA_y', 'CA_z']],
    left_on=['GENE', 'POS_PDB'], right_on=['GENE', 'POS'], how='left'
).merge(
    phylo_df[['GENE', 'MUTATION', 'N_v', 'N_v_unmixed', 'K_sub', 'Cmax', 'H_norm', 'rar_K5', 'D_KL', 'f_minor_unmixed']],
    on=['GENE', 'MUTATION'], how='left'
)
df['N_v'] = df['N_v'].fillna(0).astype(int)
df['N_v_unmixed'] = df['N_v_unmixed'].fillna(0).astype(int)
df['blosum62'] = df.apply(lambda r: float(B62[r['WT'], r['MUT']]), axis=1)
df['d_hydro'] = df.apply(lambda r: abs(HYDRO[r['MUT']] - HYDRO[r['WT']]), axis=1)
df['d_vol'] = df.apply(lambda r: abs(VOL[r['MUT']] - VOL[r['WT']]), axis=1)
df['d_charge'] = df.apply(lambda r: abs(CHARGE[r['MUT']] - CHARGE[r['WT']]), axis=1)

PHI_COLS = ['Cmax', 'rar_K5', 'H_norm', 'D_KL', 'f_minor_unmixed']
PS_NO_DG1_COLS = ['esm_llr', 'esm_z', 'esm_H', 'esm_logp_wt', 'esm_H_local5',
                  'pLDDT', 'RSA', 'contact_8A', 'blosum62', 'd_hydro', 'd_vol', 'd_charge', 'is_essential']
PS_DG1_COLS = ['esm_llr', 'esm_z', 'esm_H', 'esm_logp_wt', 'esm_H_local5',
               'pLDDT', 'RSA', 'contact_8A', 'd_G1_fold', 'blosum62', 'd_hydro', 'd_vol', 'd_charge', 'is_essential']

def safe_logit(p):
    return logit(np.clip(p, EPS_P, 1.0 - EPS_P))

def gate_weight(N_v, m0=M0_SHRINK, require_ge2=True):
    nv = np.asarray(N_v, dtype=np.float64)
    w = nv / (nv + m0)
    if require_ge2:
        w = np.where(nv >= 2.0, w, 0.0)
    return w

def apply_balanced_shrinkage(train_df, target_df, m0=M0_SHRINK):
    """Fold-internal evidence-weighted shrinkage toward class-balanced WHO v2 training midpoint mu_phi^bal."""
    obs_tr = train_df[train_df['N_v'] > 0]
    mu_bal = {}
    for c in PHI_COLS:
        m_r = float(obs_tr.loc[obs_tr['y'] == 1, c].mean())
        m_s = float(obs_tr.loc[obs_tr['y'] == 0, c].mean())
        mu_bal[c] = 0.5 * (m_r + m_s)
    out = target_df.copy()
    w = out['N_v'].to_numpy(dtype=np.float64) / (out['N_v'].to_numpy(dtype=np.float64) + m0)
    for c in PHI_COLS:
        x_obs = out[c].fillna(mu_bal[c]).to_numpy(dtype=np.float64)
        out[c] = w * x_obs + (1.0 - w) * mu_bal[c]
    return out, mu_bal

def compute_fold_dG1(train_df, target_df, default_dist=50.0):
    anchors = {}
    g1_tr = train_df[train_df['is_G1'] == 1]
    for g, grp in g1_tr.groupby('GENE'):
        anchors[g] = (grp['POS_PDB'].to_numpy(), grp[['CA_x', 'CA_y', 'CA_z']].to_numpy())
    dists = np.full(len(target_df), default_dist, dtype=np.float64)
    for idx, (_, r) in enumerate(target_df.iterrows()):
        g = r['GENE']
        if g not in anchors:
            continue
        a_pos, a_xyz = anchors[g]
        mask = (a_pos != int(r['POS_PDB']))
        if not mask.any():
            continue
        q_xyz = np.array([[r['CA_x'], r['CA_y'], r['CA_z']]])
        d = cdist(q_xyz, a_xyz[mask]).min()
        dists[idx] = float(min(d, default_dist))
    return dists

def add_interactions(X_df):
    X = X_df.copy()
    if 'is_essential' in X.columns and 'esm_z' in X.columns:
        X['ess_x_esm_z'] = X['is_essential'] * X['esm_z']
        X['ess_x_esm_H'] = X['is_essential'] * X['esm_H']
    if 'is_essential' in X.columns and 'RSA' in X.columns:
        X['ess_x_RSA'] = X['is_essential'] * X['RSA']
    if 'is_essential' in X.columns and 'd_G1_fold' in X.columns:
        X['ess_x_dG1'] = X['is_essential'] * X['d_G1_fold']
    return X

def fit_predict_ens(X_tr, y_tr, X_te):
    sc = StandardScaler()
    lr = LogisticRegression(C=0.5, max_iter=1000, class_weight='balanced', random_state=42)
    lr.fit(sc.fit_transform(X_tr), y_tr)
    p_lr = lr.predict_proba(sc.transform(X_te))[:, 1]

    gbm = lgb.LGBMClassifier(
        max_depth=3, num_leaves=7, min_child_samples=15,
        colsample_bytree=0.8, subsample=0.8, subsample_freq=1,
        learning_rate=0.05, n_estimators=80, class_weight='balanced',
        random_state=42, verbose=-1
    )
    gbm.fit(X_tr, y_tr)
    p_gb = gbm.predict_proba(X_te)[:, 1]
    return p_lr, p_gb, 0.5 * p_lr + 0.5 * p_gb

def get_inner_oof_struct(tr_df):
    """Inner 5-fold StratifiedGroupKFold by position inside tr_df for Stage-1 out-of-fold log-odds."""
    y_tr = tr_df['y'].to_numpy()
    groups = (tr_df['GENE'] + ':' + tr_df['POS_H37RV'].astype(str)).to_numpy()
    sgkf = StratifiedGroupKFold(n_splits=5)
    oof_p = np.zeros(len(tr_df), dtype=np.float64)
    for itr, ite in sgkf.split(tr_df, y_tr, groups=groups):
        X_itr = add_interactions(tr_df.iloc[itr][PS_NO_DG1_COLS])
        X_ite = add_interactions(tr_df.iloc[ite][PS_NO_DG1_COLS])
        _, _, p_ens = fit_predict_ens(X_itr, y_tr[itr], X_ite)
        oof_p[ite] = p_ens
    return safe_logit(oof_p)

def fit_offset_logreg(Z_tr, y_tr, offset_tr, w_tr, l2_reg=2.0):
    """Balanced L2 logistic residual: logit(p) = offset + w * (Z @ theta + b)."""
    n_pos = np.sum(y_tr == 1)
    n_neg = np.sum(y_tr == 0)
    n = len(y_tr)
    sw = np.where(y_tr == 1, n / (2.0 * n_pos), n / (2.0 * n_neg))

    d = Z_tr.shape[1]
    def loss_and_grad(params):
        theta = params[:d]
        b = params[d]
        delta = Z_tr @ theta + b
        eta = offset_tr + w_tr * delta
        p = expit(eta)
        # stable balanced BCE
        # log(1 + exp(eta)) - y * eta
        bce = np.logaddexp(0.0, eta) - y_tr * eta
        loss = float(np.sum(sw * bce) / n + 0.5 * l2_reg * np.sum(theta ** 2) / n)
        err = sw * (p - y_tr) * w_tr / n
        grad_theta = Z_tr.T @ err + (l2_reg / n) * theta
        grad_b = float(np.sum(err))
        return loss, np.concatenate([grad_theta, [grad_b]])

    res = minimize(loss_and_grad, np.zeros(d + 1), jac=True, method='L-BFGS-B')
    return res.x[:d], float(res.x[d])

def fit_offset_lgb(X_phi_tr, y_tr, offset_tr, N_v_tr, require_ge2=True):
    """Shallow LightGBM residual trained with fixed init_score = offset_tr on variants with active gate."""
    mask = (N_v_tr >= 2) if require_ge2 else (N_v_tr >= 1)
    X_sub = X_phi_tr.iloc[mask]
    y_sub = y_tr[mask]
    init_sub = offset_tr[mask]
    n_pos = np.sum(y_sub == 1)
    n_neg = np.sum(y_sub == 0)
    n = len(y_sub)
    sw = np.where(y_sub == 1, n / (2.0 * n_pos), n / (2.0 * n_neg))

    dtrain = lgb.Dataset(X_sub, label=y_sub, weight=sw, init_score=init_sub, free_raw_data=False)
    params = {
        'objective': 'binary',
        'max_depth': 2,
        'num_leaves': 4,
        'min_child_samples': 15,
        'colsample_bytree': 0.8,
        'subsample': 0.8,
        'subsample_freq': 1,
        'learning_rate': 0.05,
        'reg_lambda': 2.0,
        'seed': 42,
        'verbose': -1,
    }
    booster = lgb.train(params, dtrain, num_boost_round=60)
    return booster

def spec_at_sens(y_true, y_score, target_sens=0.80):
    fpr, tpr, _ = roc_curve(y_true, y_score)
    idx = np.where(tpr >= target_sens)[0]
    return float(1.0 - fpr[idx[0]]) if len(idx) > 0 else 0.0

def paired_bootstrap_delta_auroc(y_true, p_new, p_base, n_boot=2000, seed=42):
    rng = np.random.default_rng(seed)
    n = len(y_true)
    deltas = []
    for _ in range(n_boot):
        idx = rng.integers(0, n, n)
        yb = y_true[idx]
        if len(np.unique(yb)) < 2:
            continue
        deltas.append(roc_auc_score(yb, p_new[idx]) - roc_auc_score(yb, p_base[idx]))
    deltas = np.asarray(deltas)
    obs = float(roc_auc_score(y_true, p_new) - roc_auc_score(y_true, p_base))
    ci_lo, ci_hi = float(np.percentile(deltas, 2.5)), float(np.percentile(deltas, 97.5))
    # one-sided p-value for improvement > 0, and two-sided
    p_one = float(np.mean(deltas <= 0.0))
    p_two = float(min(1.0, 2.0 * min(np.mean(deltas <= 0.0), np.mean(deltas >= 0.0))))
    return {'obs': obs, 'ci95': [ci_lo, ci_hi], 'p_one': p_one, 'p_two': p_two}

MODELS = [
    'BB_FARM_dG1',
    'BB_FARM_no_dG1',
    'BC_Phi',
    'Gated_Modular_ge2',
    'Gated_Modular_smooth',
    'Gated_ResLR_ge2',
    'Gated_ResLR_smooth',
    'Gated_ResEns_ge2',
]

def run_gated_cv(df, split_name, splits, mask_mode=None):
    y = df['y'].to_numpy()
    oof = {m: np.zeros(len(df), dtype=np.float64) for m in MODELS}

    for tr_idx, te_idx in splits:
        tr_raw = df.iloc[tr_idx].copy()
        te_raw = df.iloc[te_idx].copy()
        if mask_mode == 'Nv0':
            te_raw['N_v'] = 0
            for c in PHI_COLS:
                te_raw[c] = np.nan
        elif mask_mode == 'Nv1':
            te_raw['N_v'] = 1
            te_raw['Cmax'] = 1.0
            te_raw['rar_K5'] = 1.0
            te_raw['H_norm'] = 0.0
            te_raw['D_KL'] = sing_dkl_med
            te_raw['f_minor_unmixed'] = (0.0 + M_PRIOR * glob_f_unm) / (1.0 + M_PRIOR)

        tr, mu_bal = apply_balanced_shrinkage(tr_raw, tr_raw)
        te, _ = apply_balanced_shrinkage(tr_raw, te_raw)
        tr['d_G1_fold'] = compute_fold_dG1(tr, tr)
        te['d_G1_fold'] = compute_fold_dG1(tr, te)
        y_tr = tr['y'].to_numpy()

        # Baseline: BB_FARM_dG1
        _, _, p_dg1 = fit_predict_ens(add_interactions(tr[PS_DG1_COLS]), y_tr, add_interactions(te[PS_DG1_COLS]))
        oof['BB_FARM_dG1'][te_idx] = p_dg1

        # Stage 1: BB_FARM_no_dG1 (Zero-shot Structural Prior)
        _, _, p_struct = fit_predict_ens(add_interactions(tr[PS_NO_DG1_COLS]), y_tr, add_interactions(te[PS_NO_DG1_COLS]))
        oof['BB_FARM_no_dG1'][te_idx] = p_struct
        l_struct_te = safe_logit(p_struct)

        # Standalone BC_Phi (50/50 Ens)
        _, _, p_phi = fit_predict_ens(tr[PHI_COLS], y_tr, te[PHI_COLS])
        oof['BC_Phi'][te_idx] = p_phi
        l_phi_te = safe_logit(p_phi)

        # Gate weights on test fold
        w_te_ge2 = gate_weight(te_raw['N_v'].to_numpy(), m0=M0_SHRINK, require_ge2=True)
        w_te_smooth = gate_weight(te_raw['N_v'].to_numpy(), m0=M0_SHRINK, require_ge2=False)

        # 1 & 2. Modular Log-Odds Fusion (gamma = 1.0, zero extra hyperparameters)
        oof['Gated_Modular_ge2'][te_idx] = expit(l_struct_te + w_te_ge2 * l_phi_te)
        oof['Gated_Modular_smooth'][te_idx] = expit(l_struct_te + w_te_smooth * l_phi_te)

        # Inner OOF Stage-1 log-odds for Residual models
        l_struct_oof = get_inner_oof_struct(tr)
        sc_phi = StandardScaler()
        Z_phi_tr = sc_phi.fit_transform(tr[PHI_COLS])
        Z_phi_te = sc_phi.transform(te[PHI_COLS])
        w_tr_ge2 = gate_weight(tr_raw['N_v'].to_numpy(), m0=M0_SHRINK, require_ge2=True)
        w_tr_smooth = gate_weight(tr_raw['N_v'].to_numpy(), m0=M0_SHRINK, require_ge2=False)

        # 3. Offset L2 LogReg Residual (ge2)
        th_ge2, b_ge2 = fit_offset_logreg(Z_phi_tr, y_tr, l_struct_oof, w_tr_ge2, l2_reg=2.0)
        delta_lr_ge2 = Z_phi_te @ th_ge2 + b_ge2
        oof['Gated_ResLR_ge2'][te_idx] = expit(l_struct_te + w_te_ge2 * delta_lr_ge2)

        # 4. Offset L2 LogReg Residual (smooth)
        th_sm, b_sm = fit_offset_logreg(Z_phi_tr, y_tr, l_struct_oof, w_tr_smooth, l2_reg=2.0)
        delta_lr_sm = Z_phi_te @ th_sm + b_sm
        oof['Gated_ResLR_smooth'][te_idx] = expit(l_struct_te + w_te_smooth * delta_lr_sm)

        # 5. Offset Residual Ensemble (50% Offset LogReg + 50% Offset Shallow LGBM, ge2)
        booster = fit_offset_lgb(tr[PHI_COLS], y_tr, l_struct_oof, tr_raw['N_v'].to_numpy(), require_ge2=True)
        delta_lgb_ge2 = booster.predict(te[PHI_COLS], raw_score=True)
        oof['Gated_ResEns_ge2'][te_idx] = expit(l_struct_te + w_te_ge2 * (0.5 * delta_lr_ge2 + 0.5 * delta_lgb_ge2))

    print(f"\n==================== {split_name} (mask={mask_mode}) ====================")
    summary = {}
    for m in MODELS:
        p = oof[m]
        auc = float(roc_auc_score(y, p))
        ap = float(average_precision_score(y, p))
        brier = float(brier_score_loss(y, p))
        sp80 = spec_at_sens(y, p, 0.80)
        max_diff_struct = float(np.max(np.abs(p - oof['BB_FARM_no_dG1'])))
        summary[m] = {'auroc': auc, 'auprc': ap, 'brier': brier, 'spec80': sp80, 'max_diff_vs_struct': max_diff_struct}
        print(f"  {m:22s}: AUROC={auc:.4f} | AUPRC={ap:.4f} | Brier={brier:.4f} | Spec@80={sp80:.4f} | max|d-S1|={max_diff_struct:.4e}")
    return summary, oof

pos_groups = df['GENE'] + ':' + df['POS_H37RV'].astype(str)
lpo_splits = list(StratifiedGroupKFold(n_splits=5).split(df, df['y'], groups=pos_groups))
logo_splits = list(LeaveOneGroupOut().split(df, df['y'], groups=df['GENE']))

res_lpo, oof_lpo = run_gated_cv(df, "WHO v2 5-Fold LPO", lpo_splits, mask_mode=None)
res_logo, oof_logo = run_gated_cv(df, "WHO v2 19-Gene LOGO", logo_splits, mask_mode=None)
res_nv0, oof_nv0 = run_gated_cv(df, "WHO v2 5-Fold LPO MASKED N_v=0", lpo_splits, mask_mode='Nv0')
res_nv1, oof_nv1 = run_gated_cv(df, "WHO v2 5-Fold LPO MASKED N_v=1", lpo_splits, mask_mode='Nv1')

# Paired bootstrap significance on LPO and LOGO for our gated candidates vs BB_FARM_dG1 and BB_FARM_no_dG1
y_all = df['y'].to_numpy()
boot_stats = {'lpo': {}, 'logo': {}}
print("\n==================== PAIRED BOOTSTRAP (2,000 resamples) ====================")
for m in ['Gated_Modular_ge2', 'Gated_ResLR_ge2', 'Gated_ResEns_ge2']:
    boot_stats['lpo'][m] = {
        'vs_dG1': paired_bootstrap_delta_auroc(y_all, oof_lpo[m], oof_lpo['BB_FARM_dG1']),
        'vs_no_dG1': paired_bootstrap_delta_auroc(y_all, oof_lpo[m], oof_lpo['BB_FARM_no_dG1']),
    }
    boot_stats['logo'][m] = {
        'vs_dG1': paired_bootstrap_delta_auroc(y_all, oof_logo[m], oof_logo['BB_FARM_dG1']),
        'vs_no_dG1': paired_bootstrap_delta_auroc(y_all, oof_logo[m], oof_logo['BB_FARM_no_dG1']),
    }
    b1 = boot_stats['lpo'][m]['vs_dG1']
    b2 = boot_stats['lpo'][m]['vs_no_dG1']
    b3 = boot_stats['logo'][m]['vs_dG1']
    b4 = boot_stats['logo'][m]['vs_no_dG1']
    print(f"  {m:20s} | LPO vs dG1: {b1['obs']:+.4f} (95%CI [{b1['ci95'][0]:+.4f},{b1['ci95'][1]:+.4f}], p={b1['p_two']:.4f}) | vs no_dG1: {b2['obs']:+.4f} (p={b2['p_two']:.4f})")
    print(f"  {'':20s} | LOGO vs dG1: {b3['obs']:+.4f} (95%CI [{b3['ci95'][0]:+.4f},{b3['ci95'][1]:+.4f}], p={b3['p_two']:.4f}) | vs no_dG1: {b4['obs']:+.4f} (p={b4['p_two']:.4f})")

# Check ethA S266R (trained on full WHO v2, 100% blind)
print("\n==================== ethA S266R WHO-v2-TRAINED P(R) ====================")
etha_pdb = pdb[(pdb['GENE']=='ethA') & (pdb['POS']==266)].iloc[0]
etha_ph = phylo_df[(phylo_df['GENE']=='ethA') & (phylo_df['MUTATION']=='S266R')].iloc[0]
etha_raw = pd.DataFrame([{
    'GENE': 'ethA', 'MUTATION': 'S266R', 'POS_PDB': 266, 'is_essential': 0, 'is_G1': 0,
    'esm_llr': 1.456246, 'esm_z': 1.736991, 'esm_H': 2.024881, 'esm_logp_wt': -2.507515, 'esm_H_local5': 1.925430,
    'pLDDT': float(etha_pdb['pLDDT']), 'RSA': float(etha_pdb['RSA']), 'contact_8A': int(etha_pdb['contact_8A']),
    'CA_x': float(etha_pdb['CA_x']), 'CA_y': float(etha_pdb['CA_y']), 'CA_z': float(etha_pdb['CA_z']),
    'blosum62': float(B62['S', 'R']), 'd_hydro': abs(HYDRO['R'] - HYDRO['S']),
    'd_vol': abs(VOL['R'] - VOL['S']), 'd_charge': abs(CHARGE['R'] - CHARGE['S']),
    'N_v': int(etha_ph['N_v']), 'Cmax': float(etha_ph['Cmax']), 'rar_K5': float(etha_ph['rar_K5']),
    'H_norm': float(etha_ph['H_norm']), 'D_KL': float(etha_ph['D_KL']),
    'f_minor_unmixed': float(etha_ph['f_minor_unmixed'])
}])

tr_full, _ = apply_balanced_shrinkage(df, df)
etha_shr, _ = apply_balanced_shrinkage(df, etha_raw)
tr_full['d_G1_fold'] = compute_fold_dG1(tr_full, tr_full)
etha_shr['d_G1_fold'] = compute_fold_dG1(tr_full, etha_shr)

_, _, p_dg1_e = fit_predict_ens(add_interactions(tr_full[PS_DG1_COLS]), y_all, add_interactions(etha_shr[PS_DG1_COLS]))
_, _, p_st_e = fit_predict_ens(add_interactions(tr_full[PS_NO_DG1_COLS]), y_all, add_interactions(etha_shr[PS_NO_DG1_COLS]))
_, _, p_ph_e = fit_predict_ens(tr_full[PHI_COLS], y_all, etha_shr[PHI_COLS])
l_st_e = safe_logit(p_st_e)[0]
l_ph_e = safe_logit(p_ph_e)[0]
w_e_ge2 = gate_weight(etha_raw['N_v'].to_numpy(), m0=M0_SHRINK, require_ge2=True)[0]
w_e_sm = gate_weight(etha_raw['N_v'].to_numpy(), m0=M0_SHRINK, require_ge2=False)[0]

l_st_oof_full = get_inner_oof_struct(tr_full)
sc_phi_full = StandardScaler()
Z_tr_full = sc_phi_full.fit_transform(tr_full[PHI_COLS])
Z_e = sc_phi_full.transform(etha_shr[PHI_COLS])
w_tr_full_ge2 = gate_weight(df['N_v'].to_numpy(), m0=M0_SHRINK, require_ge2=True)
w_tr_full_sm = gate_weight(df['N_v'].to_numpy(), m0=M0_SHRINK, require_ge2=False)

th_f_ge2, b_f_ge2 = fit_offset_logreg(Z_tr_full, y_all, l_st_oof_full, w_tr_full_ge2, l2_reg=2.0)
th_f_sm, b_f_sm = fit_offset_logreg(Z_tr_full, y_all, l_st_oof_full, w_tr_full_sm, l2_reg=2.0)
booster_full = fit_offset_lgb(tr_full[PHI_COLS], y_all, l_st_oof_full, df['N_v'].to_numpy(), require_ge2=True)

d_lr_e_ge2 = float((Z_e @ th_f_ge2 + b_f_ge2)[0])
d_lr_e_sm = float((Z_e @ th_f_sm + b_f_sm)[0])
d_lgb_e_ge2 = float(booster_full.predict(etha_shr[PHI_COLS], raw_score=True)[0])

etha_scores = {
    'BB_FARM_dG1': float(p_dg1_e[0]),
    'BB_FARM_no_dG1': float(p_st_e[0]),
    'BC_Phi': float(p_ph_e[0]),
    'Gated_Modular_ge2': float(expit(l_st_e + w_e_ge2 * l_ph_e)),
    'Gated_Modular_smooth': float(expit(l_st_e + w_e_sm * l_ph_e)),
    'Gated_ResLR_ge2': float(expit(l_st_e + w_e_ge2 * d_lr_e_ge2)),
    'Gated_ResLR_smooth': float(expit(l_st_e + w_e_sm * d_lr_e_sm)),
    'Gated_ResEns_ge2': float(expit(l_st_e + w_e_ge2 * (0.5 * d_lr_e_ge2 + 0.5 * d_lgb_e_ge2))),
}
for k, v in etha_scores.items():
    print(f"  ethA S266R P(R) [{k:22s}]: {v:.4f}")

# Print learned Stage-2 ResLR weights (interpretable!)
print("\n=== Full WHO v2 Gated_ResLR_ge2 weights (standardized Group Phi) ===")
reslr_weights = {c: float(w) for c, w in zip(PHI_COLS, th_f_ge2)}
reslr_weights['intercept'] = float(b_f_ge2)
print(json.dumps(reslr_weights, indent=2))

# Gate verification table
print("\n==================== BLOCKER 2 + STOP GATE SUMMARY ====================")
verdicts = {}
for m in ['Gated_Modular_ge2', 'Gated_Modular_smooth', 'Gated_ResLR_ge2', 'Gated_ResLR_smooth', 'Gated_ResEns_ge2']:
    g_auc = res_lpo[m]['auroc'] >= 0.80
    d_dg1 = res_lpo[m]['auroc'] - res_lpo['BB_FARM_dG1']['auroc']
    ds_dg1 = res_lpo[m]['spec80'] - res_lpo['BB_FARM_dG1']['spec80']
    d_nodg1 = res_lpo[m]['auroc'] - res_lpo['BB_FARM_no_dG1']['auroc']
    ds_nodg1 = res_lpo[m]['spec80'] - res_lpo['BB_FARM_no_dG1']['spec80']
    d_logo = res_logo[m]['auroc'] - res_logo['BB_FARM_no_dG1']['auroc']
    nv0_d = res_nv0[m]['auroc'] - res_nv0['BB_FARM_no_dG1']['auroc']
    nv1_d = res_nv1[m]['auroc'] - res_nv1['BB_FARM_no_dG1']['auroc']
    ok = g_auc and (d_dg1 >= 0.015) and (ds_dg1 >= 0.05) and (d_nodg1 >= 0.015) and (abs(nv0_d) < 1e-12) and (abs(nv1_d) <= 0.01)
    verdicts[m] = {
        'pass_all': bool(ok),
        'lpo_auroc': res_lpo[m]['auroc'],
        'lpo_dAUC_vs_dG1': d_dg1, 'lpo_dSpec80_vs_dG1': ds_dg1,
        'lpo_dAUC_vs_no_dG1': d_nodg1, 'lpo_dSpec80_vs_no_dG1': ds_nodg1,
        'logo_auroc': res_logo[m]['auroc'], 'logo_dAUC_vs_no_dG1': d_logo,
        'masked_nv0_dAUC': nv0_d, 'masked_nv1_dAUC': nv1_d,
        'etha_S266R_pR': etha_scores[m]
    }
    print(f"  {m:22s}: PASS={str(ok):5s} | LPO={res_lpo[m]['auroc']:.4f} (+{d_dg1:.4f} vs dG1, Sp80={res_lpo[m]['spec80']:.4f}) | LOGO={res_logo[m]['auroc']:.4f} (+{d_logo:.4f}) | Nv0={nv0_d:+.6f} | Nv1={nv1_d:+.6f} | ethA={etha_scores[m]:.4f}")

out = {
    'glob_f_unm': glob_f_unm,
    'sing_dkl_med': sing_dkl_med,
    'lpo': res_lpo,
    'logo': res_logo,
    'masked_nv0': res_nv0,
    'masked_nv1': res_nv1,
    'bootstrap': boot_stats,
    'etha_S266R': etha_scores,
    'reslr_ge2_weights': reslr_weights,
    'verdicts': verdicts,
}
with open('/workspace/lineageguard/lineageguard_v/phaseA_gated_residual.json', 'w') as f:
    json.dump(out, f, indent=2)
print("\nSaved /workspace/lineageguard/lineageguard_v/phaseA_gated_residual.json")
