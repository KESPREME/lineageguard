import warnings
warnings.filterwarnings('ignore')

import json, hashlib
import numpy as np
import pandas as pd
import duckdb
from scipy.spatial.distance import cdist
from scipy.special import expit, logit
from scipy.optimize import minimize
from scipy.stats import mannwhitneyu, spearmanr
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
import lightgbm as lgb
from Bio.Align import substitution_matrices

# 1. Verify PLAN_LineageGuard_V.md SHA-256 lock
with open('/workspace/lineageguard/lineageguard_v/PLAN_LineageGuard_V.lock') as f:
    expected_sha = f.read().strip().split()[0]
with open('/workspace/lineageguard/lineageguard_v/PLAN_LineageGuard_V.md', 'rb') as f:
    actual_sha = hashlib.sha256(f.read()).hexdigest()
assert actual_sha == expected_sha, f"PLAN LOCK MISMATCH: {actual_sha} != {expected_sha}"
print(f"Verified PLAN_LineageGuard_V.md SHA-256 lock: {actual_sha}")

HYDRO = {'I':4.5,'V':4.2,'L':3.8,'F':2.8,'C':2.5,'M':1.9,'A':1.8,'G':-0.4,'T':-0.7,'S':-0.8,
         'W':-0.9,'Y':-1.3,'P':-1.6,'H':-3.2,'E':-3.5,'Q':-3.5,'D':-3.5,'N':-3.5,'K':-3.9,'R':-4.5}
VOL = {'G':60.1,'A':88.6,'S':89.0,'C':108.5,'D':111.1,'P':112.7,'N':114.1,'T':116.1,'E':138.4,'V':140.0,
       'Q':143.8,'H':153.2,'M':162.9,'I':166.7,'L':166.7,'K':168.6,'R':173.4,'F':189.9,'Y':193.6,'W':227.8}
CHARGE = {a: 0.0 for a in HYDRO}
CHARGE.update({'K': 1.0, 'R': 1.0, 'H': 0.1, 'D': -1.0, 'E': -1.0})
B62 = substitution_matrices.load("BLOSUM62")

with open('/workspace/lineageguard/lineageguard_v/dejesus_48_genes.json') as f:
    DEJESUS = json.load(f)
with open('/workspace/lineageguard/lineageguard_v/gene_offsets.json') as f:
    OFFSETS = json.load(f)

M0_SHRINK = 5.0
EPS_P = 1e-6
DEFAULT_DG1 = 50.0
SPEC_BUDGET = -0.015

PHI_COLS = ['Cmax', 'rar_K5', 'H_norm', 'D_KL', 'f_minor_unmixed']
BA_PLM_COLS = ['esm_llr', 'esm_z', 'esm_H', 'esm_logp_wt', 'esm_H_local5', 'is_essential']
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

def compute_fold_dG1(train_df, target_df, default_dist=DEFAULT_DG1):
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
        random_state=42, verbose=-1, n_jobs=1
    )
    gbm.fit(X_tr, y_tr)
    p_gb = gbm.predict_proba(X_te)[:, 1]
    return p_lr, p_gb, 0.5 * p_lr + 0.5 * p_gb

def get_inner_oof_struct(tr_df):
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
        bce = np.logaddexp(0.0, eta) - y_tr * eta
        loss = float(np.sum(sw * bce) / n + 0.5 * l2_reg * np.sum(theta ** 2) / n)
        err = sw * (p - y_tr) * w_tr / n
        grad_theta = Z_tr.T @ err + (l2_reg / n) * theta
        grad_b = float(np.sum(err))
        return loss, np.concatenate([grad_theta, [grad_b]])
    res = minimize(loss_and_grad, np.zeros(d + 1), jac=True, method='L-BFGS-B')
    return res.x[:d], float(res.x[d])

def fit_offset_lgb(X_phi_tr, y_tr, offset_tr, N_v_tr, require_ge2=True):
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
        'objective': 'binary', 'max_depth': 2, 'num_leaves': 4, 'min_child_samples': 15,
        'colsample_bytree': 0.8, 'subsample': 0.8, 'subsample_freq': 1,
        'learning_rate': 0.05, 'reg_lambda': 2.0, 'seed': 42, 'verbose': -1, 'num_threads': 1,
    }
    return lgb.train(params, dtrain, num_boost_round=60)

# 2. Load WHO v2 training set & Eval 1B variant features
v2 = pd.read_parquet('/workspace/lineageguard/lineageguard_v/who_v2_with_esm2.parquet')
pdb = pd.read_parquet('/workspace/lineageguard/lineageguard_v/pdb_features_all48.parquet')
phylo_df = pd.read_parquet('/workspace/lineageguard/lineageguard_v/phylo_features_all48.parquet')
u_esm = pd.read_parquet('/workspace/lineageguard/lineageguard_v/eval1b_u_vars_esm2_feats.parquet')

def enrich_features(base_df):
    d = base_df.copy()
    if 'WT' not in d.columns:
        d['WT'] = d['MUTATION'].str[0]
        d['POS_H37RV'] = d['MUTATION'].str[1:-1].astype(int)
        d['MUT'] = d['MUTATION'].str[-1]
    d = d.merge(
        pdb[['GENE', 'POS', 'pLDDT', 'RSA', 'contact_8A', 'CA_x', 'CA_y', 'CA_z']],
        left_on=['GENE', 'POS_PDB'], right_on=['GENE', 'POS'], how='left'
    ).merge(
        phylo_df[['GENE', 'MUTATION', 'N_v', 'N_v_unmixed', 'K_sub', 'Cmax', 'H_norm', 'rar_K5', 'D_KL', 'f_minor_unmixed']],
        on=['GENE', 'MUTATION'], how='left'
    )
    d['N_v'] = d['N_v'].fillna(0).astype(int)
    d['N_v_unmixed'] = d['N_v_unmixed'].fillna(0).astype(int)
    # Keep unshrunk observed values for CladeGuard!
    d['Cmax_obs'] = d['Cmax'].fillna(0.0)
    d['f_minor_obs'] = d['f_minor_unmixed'].fillna(1.0)
    d['cladeguard_flag'] = (d['Cmax_obs'] > 0.85) & (d['N_v'] >= 5) & (d['f_minor_obs'] < 0.02)
    d['blosum62'] = d.apply(lambda r: float(B62[r['WT'], r['MUT']]), axis=1)
    d['d_hydro'] = d.apply(lambda r: abs(HYDRO[r['MUT']] - HYDRO[r['WT']]), axis=1)
    d['d_vol'] = d.apply(lambda r: abs(VOL[r['MUT']] - VOL[r['WT']]), axis=1)
    d['d_charge'] = d.apply(lambda r: abs(CHARGE[r['MUT']] - CHARGE[r['WT']]), axis=1)
    d['is_essential'] = d['GENE'].map(lambda g: int(DEJESUS[g]['is_essential']))
    return d

tr_raw = enrich_features(v2)
te_raw = enrich_features(u_esm)
assert te_raw['pLDDT'].isna().sum() == 0, "Missing PDB features on Eval 1B U variants!"

tr, mu_bal = apply_balanced_shrinkage(tr_raw, tr_raw)
te, _ = apply_balanced_shrinkage(tr_raw, te_raw)
tr['d_G1_fold'] = compute_fold_dG1(tr, tr, default_dist=DEFAULT_DG1)
te['d_G1_fold'] = compute_fold_dG1(tr, te, default_dist=DEFAULT_DG1)
y_tr = tr['y'].to_numpy()

# Score all 3,323 Eval 1B U missense variants ONCE from WHO v2 training set
_, _, te_raw['p_BA_PLM'] = fit_predict_ens(add_interactions(tr[BA_PLM_COLS]), y_tr, add_interactions(te[BA_PLM_COLS]))
_, _, te_raw['p_BB_FARM_dG1'] = fit_predict_ens(add_interactions(tr[PS_DG1_COLS]), y_tr, add_interactions(te[PS_DG1_COLS]))
_, _, te_raw['p_BB_FARM_no_dG1'] = fit_predict_ens(add_interactions(tr[PS_NO_DG1_COLS]), y_tr, add_interactions(te[PS_NO_DG1_COLS]))
_, _, te_raw['p_BC_Phi'] = fit_predict_ens(tr[PHI_COLS], y_tr, te[PHI_COLS])

l_struct_te = safe_logit(te_raw['p_BB_FARM_no_dG1'].to_numpy())
l_phi_te = safe_logit(te_raw['p_BC_Phi'].to_numpy())
w_te_ge2 = gate_weight(te_raw['N_v'].to_numpy(), m0=M0_SHRINK, require_ge2=True)
te_raw['p_Gated_Modular_ge2'] = expit(l_struct_te + w_te_ge2 * l_phi_te)

# Secondary ablation: Gated_ResEns_ge2
l_struct_oof = get_inner_oof_struct(tr)
sc_phi = StandardScaler()
Z_phi_tr = sc_phi.fit_transform(tr[PHI_COLS])
Z_phi_te = sc_phi.transform(te[PHI_COLS])
w_tr_ge2 = gate_weight(tr_raw['N_v'].to_numpy(), m0=M0_SHRINK, require_ge2=True)
th_ge2, b_ge2 = fit_offset_logreg(Z_phi_tr, y_tr, l_struct_oof, w_tr_ge2, l2_reg=2.0)
delta_lr_ge2 = Z_phi_te @ th_ge2 + b_ge2
booster = fit_offset_lgb(tr[PHI_COLS], y_tr, l_struct_oof, tr_raw['N_v'].to_numpy(), require_ge2=True)
delta_lgb_ge2 = booster.predict(te[PHI_COLS], raw_score=True)
te_raw['p_Gated_ResEns_ge2'] = expit(l_struct_te + w_te_ge2 * (0.5 * delta_lr_ge2 + 0.5 * delta_lgb_ge2))

# Check ethA S266R variant score & CladeGuard status
s266 = te_raw[(te_raw['GENE'] == 'ethA') & (te_raw['MUTATION'] == 'S266R')]
print("\n=== ethA S266R Variant-Level Scores ===")
print(s266[['GENE', 'MUTATION', 'N_v', 'Cmax_obs', 'f_minor_obs', 'cladeguard_flag',
            'p_BB_FARM_dG1', 'p_BB_FARM_no_dG1', 'p_BC_Phi', 'p_Gated_Modular_ge2', 'p_Gated_ResEns_ge2']].to_string(index=False))

print(f"Total Eval 1B U missense variants flagged by CladeGuard: {int(te_raw['cladeguard_flag'].sum())} / {len(te_raw)}")
te_raw.to_parquet('/workspace/lineageguard/lineageguard_v/eval1b_u_variant_scores.parquet', index=False)

# 3. Load CRyPTIC L2/L3/L4 isolate table & U-missense mapping (HARD FIREWALL!)
con = duckdb.connect()
PRIMARY_DRUGS = ['ETH', 'EMB', 'DLM', 'CFZ', 'BDQ']
SECONDARY_DRUGS = ['LEV', 'MXF']
ALL_DRUGS = PRIMARY_DRUGS + SECONDARY_DRUGS
LINEAGES = ['lineage2', 'lineage3', 'lineage4']

iso_df = con.execute("""
    SELECT p.UNIQUEID, p.DRUG, p.PREDICTION AS WHO_PRED,
           g.LINEAGE, u.BINARY_PHENOTYPE AS PHENO, u.LOG2MIC
    FROM '/workspace/lineageguard/data_g/PREDICTIONS.parquet' p
    JOIN '/workspace/lineageguard/.firecrawl/GENOMES.parquet' g ON p.UNIQUEID = g.UNIQUEID
    JOIN '/workspace/lineageguard/.firecrawl/UKMYC_PHENOTYPES.parquet' u ON p.UNIQUEID = u.UNIQUEID AND p.DRUG = u.DRUG
    WHERE g.LINEAGE IN ('lineage2', 'lineage3', 'lineage4')
      AND p.DRUG IN ('ETH', 'EMB', 'DLM', 'CFZ', 'BDQ', 'LEV', 'MXF')
      AND p.PREDICTION IN ('R', 'S', 'U')
      AND u.BINARY_PHENOTYPE IN ('R', 'S')
""").df()
# Deduplicate if any duplicate rows exist in UKMYC_PHENOTYPES
iso_df = iso_df.drop_duplicates(subset=['UNIQUEID', 'DRUG']).copy()
iso_df['y_true'] = (iso_df['PHENO'] == 'R').astype(int)
print(f"\nLoaded firewall-compliant Eval 1B isolates (L2/L3/L4, non-F, R/S pheno): {len(iso_df)} isolate-drug rows")

u_eff = con.execute("""
    WITH u_iso AS (
        SELECT DISTINCT p.UNIQUEID, p.DRUG
        FROM '/workspace/lineageguard/data_g/PREDICTIONS.parquet' p
        JOIN '/workspace/lineageguard/.firecrawl/GENOMES.parquet' g ON p.UNIQUEID = g.UNIQUEID
        JOIN '/workspace/lineageguard/.firecrawl/UKMYC_PHENOTYPES.parquet' u ON p.UNIQUEID = u.UNIQUEID AND p.DRUG = u.DRUG
        WHERE g.LINEAGE IN ('lineage2', 'lineage3', 'lineage4')
          AND p.DRUG IN ('ETH', 'EMB', 'DLM', 'CFZ', 'BDQ', 'LEV', 'MXF')
          AND p.PREDICTION = 'U'
          AND u.BINARY_PHENOTYPE IN ('R', 'S')
    )
    SELECT DISTINCT e.UNIQUEID, e.DRUG, e.GENE, e.MUTATION
    FROM '/workspace/lineageguard/data_g/EFFECTS.parquet' e
    JOIN u_iso u ON e.UNIQUEID = u.UNIQUEID AND e.DRUG = u.DRUG
    WHERE e.PREDICTION = 'U'
      AND e.GENE != 'mmpL5'
      AND regexp_matches(e.MUTATION, '^[ACDEFGHIKLMNPQRSTVWY][0-9]+[ACDEFGHIKLMNPQRSTVWY]$')
      AND substr(e.MUTATION, 1, 1) != substr(e.MUTATION, length(e.MUTATION), 1)
""").df()

# Merge variant scores onto u_eff
score_cols = ['p_BA_PLM', 'p_BB_FARM_dG1', 'p_BB_FARM_no_dG1', 'p_BC_Phi', 'p_Gated_Modular_ge2', 'p_Gated_ResEns_ge2']
u_eff = u_eff.merge(te_raw[['GENE', 'MUTATION', 'cladeguard_flag'] + score_cols], on=['GENE', 'MUTATION'], how='left')
assert u_eff['p_Gated_Modular_ge2'].isna().sum() == 0, "Missing variant scores in u_eff!"

# Build isolate-level max scores for each model mode
MODEL_MODES = [
    ('BB_FARM_dG1', 'Inductive', 'p_BB_FARM_dG1', False),
    ('BB_FARM_no_dG1', 'Inductive', 'p_BB_FARM_no_dG1', False),
    ('BC_Phi', 'Unlabeled-Surveillance', 'p_BC_Phi', False),
    ('Gated_Modular_ge2', 'Unlabeled-Surveillance', 'p_Gated_Modular_ge2', False),
    ('Gated_Modular_ge2_CG', 'Unlabeled-Surveillance+CladeGuard', 'p_Gated_Modular_ge2', True),
    ('Gated_ResEns_ge2_CG', 'Unlabeled-Surveillance+CladeGuard', 'p_Gated_ResEns_ge2', True),
]

# Precompute max score per (UNIQUEID, DRUG)
u_has_miss = u_eff.groupby(['UNIQUEID', 'DRUG']).size().rename('n_u_missense').reset_index()
s266_carriers = set(u_eff[(u_eff['DRUG'] == 'ETH') & (u_eff['GENE'] == 'ethA') & (u_eff['MUTATION'] == 'S266R')]['UNIQUEID'])

iso_df = iso_df.merge(u_has_miss, on=['UNIQUEID', 'DRUG'], how='left')
iso_df['n_u_missense'] = iso_df['n_u_missense'].fillna(0).astype(int)
iso_df['has_ethA_S266R'] = (iso_df['DRUG'] == 'ETH') & (iso_df['UNIQUEID'].isin(s266_carriers))

for mname, mode_lbl, col, use_cg in MODEL_MODES:
    sub = u_eff[~u_eff['cladeguard_flag']] if use_cg else u_eff
    mx = sub.groupby(['UNIQUEID', 'DRUG'])[col].max().rename(f'score_{mname}').reset_index()
    iso_df = iso_df.merge(mx, on=['UNIQUEID', 'DRUG'], how='left')
    # Only U isolates can be rescued; non-missense U or CG-emptied U get 0.0
    iso_df[f'score_{mname}'] = np.where(iso_df['WHO_PRED'] == 'U', iso_df[f'score_{mname}'].fillna(0.0), 0.0)

def calibrate_tau_smallest(train_df, score_col, spec_budget=SPEC_BUDGET):
    """Deterministic smallest tau on sorted unique positive U-isolate scores in train_df with dSpec >= spec_budget; else 1.01."""
    n_s_tot = int((train_df['y_true'] == 0).sum())
    if n_s_tot == 0:
        return 1.01
    u_tr = train_df[(train_df['WHO_PRED'] == 'U') & (train_df[score_col] > 0.0)]
    if len(u_tr) == 0:
        return 1.01
    scores = u_tr[score_col].to_numpy()
    y_u = u_tr['y_true'].to_numpy()
    cands = np.sort(np.unique(scores))
    for tau in cands:
        resc = scores >= tau
        fp_resc = int(np.sum(resc & (y_u == 0)))
        dspec = -fp_resc / n_s_tot
        if dspec >= spec_budget - 1e-12:
            return float(tau)
    return 1.01

def eval_fold(df_fold, score_col, tau):
    y = df_fold['y_true'].to_numpy()
    n_r = int((y == 1).sum())
    n_s = int((y == 0).sum())
    base_r = (df_fold['WHO_PRED'] == 'R').to_numpy()
    resc = (df_fold['WHO_PRED'] == 'U').to_numpy() & (df_fold[score_col].to_numpy() >= tau)
    new_r = base_r | resc
    tp_base = int(np.sum(base_r & (y == 1)))
    fp_base = int(np.sum(base_r & (y == 0)))
    tp_resc = int(np.sum(resc & (y == 1)))
    fp_resc = int(np.sum(resc & (y == 0)))
    sens_base = tp_base / n_r if n_r else float('nan')
    spec_base = 1.0 - fp_base / n_s if n_s else float('nan')
    sens_new = (tp_base + tp_resc) / n_r if n_r else float('nan')
    spec_new = 1.0 - (fp_base + fp_resc) / n_s if n_s else float('nan')
    s266_fp = int(np.sum(resc & (y == 0) & df_fold['has_ethA_S266R'].to_numpy()))
    s266_s_tot = int(np.sum((df_fold['WHO_PRED'] == 'U').to_numpy() & (y == 0) & df_fold['has_ethA_S266R'].to_numpy()))
    return {
        'n': len(df_fold), 'n_r': n_r, 'n_s': n_s,
        'n_u': int((df_fold['WHO_PRED'] == 'U').sum()),
        'n_u_miss': int(((df_fold['WHO_PRED'] == 'U') & (df_fold['n_u_missense'] > 0)).sum()),
        'tau': float(tau),
        'tp_base': tp_base, 'fp_base': fp_base,
        'tp_resc': tp_resc, 'fp_resc': fp_resc,
        'sens_base': float(sens_base), 'spec_base': float(spec_base),
        'sens_new': float(sens_new), 'spec_new': float(spec_new),
        'dSens': float(sens_new - sens_base), 'dSpec': float(spec_new - spec_base),
        's266_fp': s266_fp, 's266_s_tot': s266_s_tot,
    }, resc

eval1b_results = {'plan_sha256': actual_sha, 'drugs': {}, 'mic_check': {}}

for drug in ALL_DRUGS:
    d_df = iso_df[iso_df['DRUG'] == drug].copy().reset_index(drop=True)
    panel_type = "CO-PRIMARY" if drug == 'ETH' else ("PRIMARY-5" if drug in PRIMARY_DRUGS else "SECONDARY")
    print(f"\n==================== EVAL 1B LOLO: {drug} [{panel_type}] (N={len(d_df)}, R={(d_df['y_true']==1).sum()}, S={(d_df['y_true']==0).sum()}, U={(d_df['WHO_PRED']=='U').sum()}, U_miss={((d_df['WHO_PRED']=='U')&(d_df['n_u_missense']>0)).sum()}) ====================")
    eval1b_results['drugs'][drug] = {'panel': panel_type, 'models': {}}

    for mname, mode_lbl, _, _ in MODEL_MODES:
        scol = f'score_{mname}'
        fold_res = {}
        oof_resc = np.zeros(len(d_df), dtype=bool)
        for lin in LINEAGES:
            tr_lin = d_df[d_df['LINEAGE'] != lin]
            te_mask = (d_df['LINEAGE'] == lin).to_numpy()
            te_lin = d_df[te_mask]
            tau = calibrate_tau_smallest(tr_lin, scol, SPEC_BUDGET)
            fr, resc_lin = eval_fold(te_lin, scol, tau)
            fold_res[lin] = fr
            oof_resc[te_mask] = resc_lin

        # Pooled out-of-lineage LOLO metrics
        n_r = int((d_df['y_true'] == 1).sum())
        n_s = int((d_df['y_true'] == 0).sum())
        tp_base = sum(f['tp_base'] for f in fold_res.values())
        fp_base = sum(f['fp_base'] for f in fold_res.values())
        tp_resc = sum(f['tp_resc'] for f in fold_res.values())
        fp_resc = sum(f['fp_resc'] for f in fold_res.values())
        sens_base = tp_base / n_r
        spec_base = 1.0 - fp_base / n_s
        sens_new = (tp_base + tp_resc) / n_r
        spec_new = 1.0 - (fp_base + fp_resc) / n_s
        pooled = {
            'sens_base': float(sens_base), 'spec_base': float(spec_base),
            'sens_new': float(sens_new), 'spec_new': float(spec_new),
            'dSens': float(sens_new - sens_base), 'dSpec': float(spec_new - spec_base),
            'tp_resc': tp_resc, 'fp_resc': fp_resc,
            'ppv_resc': float(tp_resc / (tp_resc + fp_resc)) if (tp_resc + fp_resc) > 0 else float('nan'),
        }
        eval1b_results['drugs'][drug]['models'][mname] = {
            'mode': mode_lbl, 'pooled': pooled, 'by_lineage': fold_res
        }
        l2_str = ""
        if drug == 'ETH':
            l2 = fold_res['lineage2']
            l2_str = f" | L2: dSens={l2['dSens']:+.4f}, dSpec={l2['dSpec']:+.4f}, S266R_FP={l2['s266_fp']}/{l2['s266_s_tot']}"
        print(f"  {mname:21s} [{mode_lbl:33s}]: Pooled dSens={pooled['dSens']:+.4f} ({tp_resc:3d} TP) | dSpec={pooled['dSpec']:+.4f} ({fp_resc:3d} FP){l2_str}")

        # Secondary MIC check for Gated_Modular_ge2 and Gated_Modular_ge2_CG
        if mname in ('Gated_Modular_ge2', 'Gated_Modular_ge2_CG'):
            u_mic = d_df[(d_df['WHO_PRED'] == 'U') & (d_df['n_u_missense'] > 0) & d_df['LOG2MIC'].notna()].copy()
            u_mic['pred_R'] = oof_resc[(d_df['WHO_PRED'] == 'U') & (d_df['n_u_missense'] > 0) & d_df['LOG2MIC'].notna()]
            r_mics = u_mic.loc[u_mic['pred_R'], 'LOG2MIC'].to_numpy()
            s_mics = u_mic.loc[~u_mic['pred_R'], 'LOG2MIC'].to_numpy()
            rho, p_sp = spearmanr(u_mic[scol].to_numpy(), u_mic['LOG2MIC'].to_numpy()) if len(u_mic) >= 3 else (float('nan'), float('nan'))
            if len(r_mics) >= 1 and len(s_mics) >= 1:
                u_stat, p_mw_two = mannwhitneyu(r_mics, s_mics, alternative='two-sided')
                _, p_mw_gt = mannwhitneyu(r_mics, s_mics, alternative='greater')
                mic_rec = {
                    'n_u_mic': len(u_mic), 'n_pred_R': len(r_mics), 'n_pred_S': len(s_mics),
                    'median_log2mic_R': float(np.median(r_mics)), 'median_log2mic_S': float(np.median(s_mics)),
                    'mean_log2mic_R': float(np.mean(r_mics)), 'mean_log2mic_S': float(np.mean(s_mics)),
                    'delta_median_log2mic': float(np.median(r_mics) - np.median(s_mics)),
                    'mw_u': float(u_stat), 'mw_p_two': float(p_mw_two), 'mw_p_greater': float(p_mw_gt),
                    'spearman_rho': float(rho), 'spearman_p': float(p_sp),
                }
            else:
                mic_rec = {
                    'n_u_mic': len(u_mic), 'n_pred_R': len(r_mics), 'n_pred_S': len(s_mics),
                    'spearman_rho': float(rho), 'spearman_p': float(p_sp), 'note': 'abstained_or_single_group'
                }
            eval1b_results['mic_check'].setdefault(drug, {})[mname] = mic_rec

print("\n==================== SECONDARY MANN-WHITNEY LOG2MIC CHECK (U missense isolates, LOLO OOF) ====================")
for drug in ALL_DRUGS:
    for mname in ('Gated_Modular_ge2', 'Gated_Modular_ge2_CG'):
        r = eval1b_results['mic_check'][drug][mname]
        if 'mw_p_two' in r:
            print(f"  {drug} | {mname:21s}: n_R={r['n_pred_R']:3d} (med={r['median_log2mic_R']:+.2f}, mean={r['mean_log2mic_R']:+.2f}) vs n_S={r['n_pred_S']:4d} (med={r['median_log2mic_S']:+.2f}, mean={r['mean_log2mic_S']:+.2f}) | MW p={r['mw_p_two']:.2e} | Spearman rho={r['spearman_rho']:+.3f} (p={r['spearman_p']:.2e})")
        else:
            print(f"  {drug} | {mname:21s}: n_R={r['n_pred_R']:3d}, n_S={r['n_pred_S']:4d} ({r.get('note')}) | Spearman rho={r['spearman_rho']:+.3f} (p={r['spearman_p']:.2e})")

# Endpoint 1B check on ETH
print("\n==================== ENDPOINT 1B CHECK (ETH CO-PRIMARY LOLO) ====================")
for mname in ('BB_FARM_dG1', 'BB_FARM_no_dG1', 'Gated_Modular_ge2', 'Gated_Modular_ge2_CG', 'Gated_ResEns_ge2_CG'):
    p = eval1b_results['drugs']['ETH']['models'][mname]['pooled']
    l2 = eval1b_results['drugs']['ETH']['models'][mname]['by_lineage']['lineage2']
    passed = (p['dSens'] >= 0.02) and (p['dSpec'] >= -0.015)
    print(f"  {mname:21s}: Pooled dSens={p['dSens']:+.4f} (>=+0.02?), dSpec={p['dSpec']:+.4f} (>=-0.015?) -> {'PASS' if passed else 'FAIL'} | L2 dSpec={l2['dSpec']:+.4f}, ethA S266R FP={l2['s266_fp']}/{l2['s266_s_tot']} (Study G: 163/366)")

with open('/workspace/lineageguard/lineageguard_v/eval1b_unblinded_results.json', 'w') as f:
    json.dump(eval1b_results, f, indent=2)
print("\nSaved /workspace/lineageguard/lineageguard_v/eval1b_unblinded_results.json")
