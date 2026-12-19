import warnings
warnings.filterwarnings('ignore')

import re, json, math, hashlib
import numpy as np
import pandas as pd
import openpyxl
from scipy.spatial.distance import cdist
from scipy.special import expit, logit
from scipy.optimize import minimize
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score, average_precision_score, brier_score_loss, roc_curve
import lightgbm as lgb
from Bio.Align import substitution_matrices

# Verify PLAN_LineageGuard_V.md lock hash before unblinding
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

AA3TO1 = {
    'Ala':'A','Arg':'R','Asn':'N','Asp':'D','Cys':'C','Gln':'Q','Glu':'E','Gly':'G',
    'His':'H','Ile':'I','Leu':'L','Lys':'K','Met':'M','Phe':'F','Pro':'P','Ser':'S',
    'Thr':'T','Trp':'W','Tyr':'Y','Val':'V'
}
CORE_23 = {
    'rpoB', 'gyrA', 'gyrB', 'embB', 'inhA', 'atpE', 'rplC', 'rpsL', 'fabG1',
    'pncA', 'katG', 'ethA', 'gid', 'Rv0678', 'tlyA', 'ddn', 'fbiA', 'fbiB', 'fbiC', 'pepQ', 'eis', 'fgd1', 'Rv2983'
}

with open('/workspace/lineageguard/lineageguard_v/dejesus_48_genes.json') as f:
    DEJESUS = json.load(f)
with open('/workspace/lineageguard/lineageguard_v/gene_offsets.json') as f:
    OFFSETS = json.load(f)

M0_SHRINK = 5.0
EPS_P = 1e-6  # Mandatory Lock Clause 1
DEFAULT_DG1 = 50.0  # Mandatory Lock Clause 4

PHI_COLS = ['Cmax', 'rar_K5', 'H_norm', 'D_KL', 'f_minor_unmixed']
B0_COLS = ['is_essential']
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

def spec_at_sens(y_true, y_score, target_sens=0.80):
    if len(np.unique(y_true)) < 2:
        return float('nan')
    fpr, tpr, _ = roc_curve(y_true, y_score)
    idx = np.where(tpr >= target_sens)[0]
    return float(1.0 - fpr[idx[0]]) if len(idx) > 0 else 0.0

def paired_boot_delta(y_true, p_new, p_base, clusters=None, n_boot=2000, seed=42):
    rng = np.random.default_rng(seed)
    y_true = np.asarray(y_true)
    p_new = np.asarray(p_new)
    p_base = np.asarray(p_base)
    if len(np.unique(y_true)) < 2:
        return {'obs': float('nan'), 'ci95': [float('nan'), float('nan')], 'p_one': float('nan'), 'p_two': float('nan')}
    obs = float(roc_auc_score(y_true, p_new) - roc_auc_score(y_true, p_base))
    deltas = []
    if clusters is None:
        n = len(y_true)
        for _ in range(n_boot):
            idx = rng.integers(0, n, n)
            yb = y_true[idx]
            if len(np.unique(yb)) < 2:
                continue
            deltas.append(roc_auc_score(yb, p_new[idx]) - roc_auc_score(yb, p_base[idx]))
    else:
        cl_arr = np.asarray(clusters)
        uniq_cl = np.unique(cl_arr)
        cl_to_idx = {c: np.where(cl_arr == c)[0] for c in uniq_cl}
        nc = len(uniq_cl)
        for _ in range(n_boot):
            sampled = rng.choice(uniq_cl, size=nc, replace=True)
            idx = np.concatenate([cl_to_idx[c] for c in sampled])
            yb = y_true[idx]
            if len(np.unique(yb)) < 2:
                continue
            deltas.append(roc_auc_score(yb, p_new[idx]) - roc_auc_score(yb, p_base[idx]))
    deltas = np.asarray(deltas)
    ci_lo, ci_hi = float(np.percentile(deltas, 2.5)), float(np.percentile(deltas, 97.5))
    p_one = float(np.mean(deltas <= 0.0))
    p_two = float(min(1.0, 2.0 * min(np.mean(deltas <= 0.0), np.mean(deltas >= 0.0))))
    return {'obs': obs, 'ci95': [ci_lo, ci_hi], 'p_one': p_one, 'p_two': p_two}

def boot_auroc_ci(y_true, p_score, clusters=None, n_boot=2000, seed=42):
    rng = np.random.default_rng(seed)
    y_true = np.asarray(y_true)
    p_score = np.asarray(p_score)
    if len(np.unique(y_true)) < 2:
        return [float('nan'), float('nan')]
    vals = []
    if clusters is None:
        n = len(y_true)
        for _ in range(n_boot):
            idx = rng.integers(0, n, n)
            yb = y_true[idx]
            if len(np.unique(yb)) < 2:
                continue
            vals.append(roc_auc_score(yb, p_score[idx]))
    else:
        cl_arr = np.asarray(clusters)
        uniq_cl = np.unique(cl_arr)
        cl_to_idx = {c: np.where(cl_arr == c)[0] for c in uniq_cl}
        nc = len(uniq_cl)
        for _ in range(n_boot):
            sampled = rng.choice(uniq_cl, size=nc, replace=True)
            idx = np.concatenate([cl_to_idx[c] for c in sampled])
            yb = y_true[idx]
            if len(np.unique(yb)) < 2:
                continue
            vals.append(roc_auc_score(yb, p_score[idx]))
    return [float(np.percentile(vals, 2.5)), float(np.percentile(vals, 97.5))]

# 1. Load WHO v2 training table (N=440)
v2 = pd.read_parquet('/workspace/lineageguard/lineageguard_v/who_v2_with_esm2.parquet')
pdb = pd.read_parquet('/workspace/lineageguard/lineageguard_v/pdb_features_all48.parquet')
phylo_df = pd.read_parquet('/workspace/lineageguard/lineageguard_v/phylo_features_all48.parquet')

def enrich_features(base_df):
    d = base_df.merge(
        pdb[['GENE', 'POS', 'pLDDT', 'RSA', 'contact_8A', 'CA_x', 'CA_y', 'CA_z']],
        left_on=['GENE', 'POS_PDB'], right_on=['GENE', 'POS'], how='left'
    ).merge(
        phylo_df[['GENE', 'MUTATION', 'N_v', 'N_v_unmixed', 'K_sub', 'Cmax', 'H_norm', 'rar_K5', 'D_KL', 'f_minor_unmixed']],
        on=['GENE', 'MUTATION'], how='left'
    )
    d['N_v'] = d['N_v'].fillna(0).astype(int)
    d['N_v_unmixed'] = d['N_v_unmixed'].fillna(0).astype(int)
    d['blosum62'] = d.apply(lambda r: float(B62[r['WT'], r['MUT']]), axis=1)
    d['d_hydro'] = d.apply(lambda r: abs(HYDRO[r['MUT']] - HYDRO[r['WT']]), axis=1)
    d['d_vol'] = d.apply(lambda r: abs(VOL[r['MUT']] - VOL[r['WT']]), axis=1)
    d['d_charge'] = d.apply(lambda r: abs(CHARGE[r['MUT']] - CHARGE[r['WT']]), axis=1)
    d['is_essential'] = d['GENE'].map(lambda g: int(DEJESUS[g]['is_essential']))
    return d

tr_raw = enrich_features(v2)
assert len(tr_raw) == 440, f"Expected 440 WHO v2 variants, got {len(tr_raw)}"

# 2. Unblind WHO v3 (B09961-eng.xlsx) ONCE
wb = openpyxl.load_workbook('/workspace/lineageguard/panel_sources/B09961-eng.xlsx', read_only=True, data_only=True)
ws = wb['Simplified_Graded_Mutation_List']
it = ws.iter_rows(values_only=True)
hdr = list(next(it))
assert hdr[0] == 'drug' and hdr[1] == 'variant' and hdr[14] == 'SUPPORTING DATASET' and hdr[16] == 'FINAL CONFIDENCE GRADING'

pat = re.compile(r'^([A-Za-z0-9_]+)_p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})$')
v2_pairs = set(zip(tr_raw['GENE'], tr_raw['MUTATION']))

v3_rows = []
grade_counts = {}
for row in it:
    code = row[18]
    if code not in (4, 5):
        continue
    drug = str(row[0]) if row[0] else ''
    var = str(row[1]) if row[1] else ''
    ds = str(row[14]) if row[14] else ''
    grade = str(row[16]) if row[16] else ''
    m = pat.match(var)
    if not m:
        continue
    gene, a1, pos_s, a2 = m.groups()
    if a1 not in AA3TO1 or a2 not in AA3TO1 or a1 == a2 or gene == 'mmpL5':
        continue
    grade_counts[grade] = grade_counts.get(grade, 0) + 1
    if grade.startswith('1)') or grade.startswith('2)'):
        y_val = 1
    elif grade.startswith('4)') or grade.startswith('5)'):
        y_val = 0
    else:
        y_val = -1
    pos = int(pos_s)
    mut1 = f"{AA3TO1[a1]}{pos}{AA3TO1[a2]}"
    v3_rows.append({
        'code': int(code), 'drug': drug, 'GENE': gene, 'MUTATION': mut1,
        'WT': AA3TO1[a1], 'POS_H37RV': pos, 'MUT': AA3TO1[a2],
        'POS_PDB': pos + OFFSETS.get(gene, 0),
        'SUPPORTING_DATASET': ds, 'FINAL_GRADE': grade, 'y': y_val,
        'in_O_v2': (gene, mut1) in v2_pairs,
        'in_core23': gene in CORE_23,
    })
wb.close()

print("\n=== WHO v3 FINAL CONFIDENCE GRADING DISTRIBUTION (code=4 & 5 missense) ===")
for k, v in sorted(grade_counts.items()):
    print(f"  {k}: {v}")

v3_df = pd.DataFrame(v3_rows)
assert (v3_df['y'] == -1).sum() == 0, f"Unexpected non-R/S grades: {v3_df[v3_df['y'] == -1]['FINAL_GRADE'].value_counts().to_dict()}"

# Merge ESM-2 + PDB + Phylo features
v3_esm = pd.read_parquet('/workspace/lineageguard/lineageguard_v/who_v3_esm2_feats.parquet')
v3_df = v3_df.merge(v3_esm.drop(columns=['POS_PDB']), on=['GENE', 'MUTATION'], how='left')
assert v3_df['esm_llr'].isna().sum() == 0, "Missing ESM-2 features on WHO v3!"
te_raw = enrich_features(v3_df)
assert te_raw['pLDDT'].isna().sum() == 0, "Missing PDB features on WHO v3!"

# 3. Fit ALL frozen models on WHO v2 (N=440) and predict on WHO v3
tr, mu_bal = apply_balanced_shrinkage(tr_raw, tr_raw)
te, _ = apply_balanced_shrinkage(tr_raw, te_raw)
tr['d_G1_fold'] = compute_fold_dG1(tr, tr, default_dist=DEFAULT_DG1)
te['d_G1_fold'] = compute_fold_dG1(tr, te, default_dist=DEFAULT_DG1)
y_tr = tr['y'].to_numpy()

preds = {}
_, _, preds['B0_Prior'] = fit_predict_ens(tr[B0_COLS], y_tr, te[B0_COLS])
_, _, preds['BA_PLM'] = fit_predict_ens(add_interactions(tr[BA_PLM_COLS]), y_tr, add_interactions(te[BA_PLM_COLS]))
_, _, preds['BB_FARM_dG1'] = fit_predict_ens(add_interactions(tr[PS_DG1_COLS]), y_tr, add_interactions(te[PS_DG1_COLS]))
_, _, preds['BB_FARM_no_dG1'] = fit_predict_ens(add_interactions(tr[PS_NO_DG1_COLS]), y_tr, add_interactions(te[PS_NO_DG1_COLS]))
_, _, preds['BC_Phi'] = fit_predict_ens(tr[PHI_COLS], y_tr, te[PHI_COLS])

l_struct_te = safe_logit(preds['BB_FARM_no_dG1'])
l_phi_te = safe_logit(preds['BC_Phi'])
w_te_ge2 = gate_weight(te_raw['N_v'].to_numpy(), m0=M0_SHRINK, require_ge2=True)

# PRIMARY: Gated_Modular_ge2
preds['Gated_Modular_ge2'] = expit(l_struct_te + w_te_ge2 * l_phi_te)

# SECONDARY ABLATION: Gated_ResEns_ge2
l_struct_oof = get_inner_oof_struct(tr)
sc_phi = StandardScaler()
Z_phi_tr = sc_phi.fit_transform(tr[PHI_COLS])
Z_phi_te = sc_phi.transform(te[PHI_COLS])
w_tr_ge2 = gate_weight(tr_raw['N_v'].to_numpy(), m0=M0_SHRINK, require_ge2=True)
th_ge2, b_ge2 = fit_offset_logreg(Z_phi_tr, y_tr, l_struct_oof, w_tr_ge2, l2_reg=2.0)
delta_lr_ge2 = Z_phi_te @ th_ge2 + b_ge2
booster = fit_offset_lgb(tr[PHI_COLS], y_tr, l_struct_oof, tr_raw['N_v'].to_numpy(), require_ge2=True)
delta_lgb_ge2 = booster.predict(te[PHI_COLS], raw_score=True)
preds['Gated_ResEns_ge2'] = expit(l_struct_te + w_te_ge2 * (0.5 * delta_lr_ge2 + 0.5 * delta_lgb_ge2))

MODEL_ORDER = ['B0_Prior', 'BA_PLM', 'BB_FARM_dG1', 'BB_FARM_no_dG1', 'BC_Phi', 'Gated_Modular_ge2', 'Gated_ResEns_ge2']

# Fit secondary LPO-OOF Platt calibrators on WHO v2 ONLY
pos_groups = tr_raw['GENE'] + ':' + tr_raw['POS_H37RV'].astype(str)
lpo_splits = list(StratifiedGroupKFold(n_splits=5).split(tr_raw, y_tr, groups=pos_groups))
oof_v2 = {m: np.zeros(len(tr_raw)) for m in MODEL_ORDER}
for tr_i, te_i in lpo_splits:
    tr_f_raw = tr_raw.iloc[tr_i].copy()
    te_f_raw = tr_raw.iloc[te_i].copy()
    tr_f, _ = apply_balanced_shrinkage(tr_f_raw, tr_f_raw)
    te_f, _ = apply_balanced_shrinkage(tr_f_raw, te_f_raw)
    tr_f['d_G1_fold'] = compute_fold_dG1(tr_f, tr_f, default_dist=DEFAULT_DG1)
    te_f['d_G1_fold'] = compute_fold_dG1(tr_f, te_f, default_dist=DEFAULT_DG1)
    yf = tr_f['y'].to_numpy()
    _, _, oof_v2['B0_Prior'][te_i] = fit_predict_ens(tr_f[B0_COLS], yf, te_f[B0_COLS])
    _, _, oof_v2['BA_PLM'][te_i] = fit_predict_ens(add_interactions(tr_f[BA_PLM_COLS]), yf, add_interactions(te_f[BA_PLM_COLS]))
    _, _, oof_v2['BB_FARM_dG1'][te_i] = fit_predict_ens(add_interactions(tr_f[PS_DG1_COLS]), yf, add_interactions(te_f[PS_DG1_COLS]))
    _, _, p_s = fit_predict_ens(add_interactions(tr_f[PS_NO_DG1_COLS]), yf, add_interactions(te_f[PS_NO_DG1_COLS]))
    oof_v2['BB_FARM_no_dG1'][te_i] = p_s
    _, _, p_p = fit_predict_ens(tr_f[PHI_COLS], yf, te_f[PHI_COLS])
    oof_v2['BC_Phi'][te_i] = p_p
    wf_te = gate_weight(te_f_raw['N_v'].to_numpy(), m0=M0_SHRINK, require_ge2=True)
    oof_v2['Gated_Modular_ge2'][te_i] = expit(safe_logit(p_s) + wf_te * safe_logit(p_p))
    ls_oof = get_inner_oof_struct(tr_f)
    sc_f = StandardScaler()
    Zf_tr = sc_f.fit_transform(tr_f[PHI_COLS])
    Zf_te = sc_f.transform(te_f[PHI_COLS])
    wf_tr = gate_weight(tr_f_raw['N_v'].to_numpy(), m0=M0_SHRINK, require_ge2=True)
    th_f, b_f = fit_offset_logreg(Zf_tr, yf, ls_oof, wf_tr, l2_reg=2.0)
    dlr_f = Zf_te @ th_f + b_f
    bst_f = fit_offset_lgb(tr_f[PHI_COLS], yf, ls_oof, tr_f_raw['N_v'].to_numpy(), require_ge2=True)
    dlgb_f = bst_f.predict(te_f[PHI_COLS], raw_score=True)
    oof_v2['Gated_ResEns_ge2'][te_i] = expit(safe_logit(p_s) + wf_te * (0.5 * dlr_f + 0.5 * dlgb_f))

platt_preds = {}
platt_params = {}
for m in MODEL_ORDER:
    cal = LogisticRegression(C=1e6, max_iter=1000)
    cal.fit(safe_logit(oof_v2[m]).reshape(-1, 1), y_tr)
    platt_preds[m] = cal.predict_proba(safe_logit(preds[m]).reshape(-1, 1))[:, 1]
    platt_params[m] = {'slope': float(cal.coef_[0][0]), 'intercept': float(cal.intercept_[0])}

for m in MODEL_ORDER:
    te_raw[f'p_{m}'] = preds[m]
    te_raw[f'p_platt_{m}'] = platt_preds[m]

te_raw.to_parquet('/workspace/lineageguard/lineageguard_v/eval1a_predictions.parquet', index=False)

# Helper to build deduplicated unique (GENE, MUTATION) dataframe with discordant logging
def dedup_unique_pairs(sub_df, label):
    grp = sub_df.groupby(['GENE', 'MUTATION'])['y'].nunique()
    disc = grp[grp > 1].index.tolist()
    if disc:
        print(f"  [{label}] DISCORDANT R vs S across drugs ({len(disc)} pairs) — EXCLUDED from binary unique-pair AUROC:")
        for g, mut in disc:
            rows = sub_df[(sub_df['GENE'] == g) & (sub_df['MUTATION'] == mut)][['drug', 'FINAL_GRADE', 'y', 'SUPPORTING_DATASET']]
            print(f"    {g} {mut}: {rows.to_dict('records')}")
    else:
        print(f"  [{label}] Discordant R vs S across drugs: 0")
    clean = sub_df[~sub_df.set_index(['GENE', 'MUTATION']).index.isin(disc)].copy()
    # For SUPPORTING_DATASET on unique pairs: mark 'WHO' only if ALL rows for that pair are 'WHO' (strictly non-CRyPTIC)
    ds_all_who = clean.groupby(['GENE', 'MUTATION'])['SUPPORTING_DATASET'].apply(lambda s: all(x == 'WHO' for x in s))
    uniq = clean.drop_duplicates(subset=['GENE', 'MUTATION']).copy()
    uniq['strictly_WHO'] = [bool(ds_all_who.loc[(g, m)]) for g, m in zip(uniq['GENE'], uniq['MUTATION'])]
    return uniq, disc

def evaluate_slice(df_slice, name, clustered=False):
    y = df_slice['y'].to_numpy()
    n = len(df_slice)
    n_r = int((y == 1).sum())
    n_s = int((y == 0).sum())
    cl = (df_slice['GENE'] + ':' + df_slice['MUTATION']).to_numpy() if clustered else None
    print(f"\n==================== {name} (n={n}, R={n_r}, S={n_s}, clustered={clustered}) ====================")
    out = {'n': n, 'n_r': n_r, 'n_s': n_s, 'clustered': clustered, 'models': {}, 'deltas': {}}
    if n_r == 0 or n_s == 0:
        print("  [SKIPPED AUROC: single class only]")
        return out
    for m in MODEL_ORDER:
        p = df_slice[f'p_{m}'].to_numpy()
        p_pl = df_slice[f'p_platt_{m}'].to_numpy()
        auc = float(roc_auc_score(y, p))
        ci = boot_auroc_ci(y, p, clusters=cl)
        ap = float(average_precision_score(y, p))
        brier = float(brier_score_loss(y, p))
        brier_pl = float(brier_score_loss(y, p_pl))
        sp80 = spec_at_sens(y, p, 0.80)
        out['models'][m] = {
            'auroc': auc, 'auroc_ci95': ci, 'auprc': ap, 'spec80': sp80,
            'brier': brier, 'brier_platt': brier_pl
        }
        print(f"  {m:18s}: AUROC={auc:.4f} [{ci[0]:.4f},{ci[1]:.4f}] | AUPRC={ap:.4f} | Spec@80={sp80:.4f} | Brier={brier:.4f} (Platt:{brier_pl:.4f})")

    for cand in ['Gated_Modular_ge2', 'Gated_ResEns_ge2']:
        for base in ['BB_FARM_dG1', 'BB_FARM_no_dG1', 'BA_PLM']:
            d = paired_boot_delta(y, df_slice[f'p_{cand}'].to_numpy(), df_slice[f'p_{base}'].to_numpy(), clusters=cl)
            out['deltas'][f'{cand}_vs_{base}'] = d
            print(f"  DELTA {cand} - {base:14s}: {d['obs']:+.4f} [{d['ci95'][0]:+.4f}, {d['ci95'][1]:+.4f}] (p_one={d['p_one']:.4f}, p_two={d['p_two']:.4f})")
    return out

results = {'plan_sha256': actual_sha, 'grade_counts': grade_counts, 'platt_params': platt_params, 'slices': {}}

# Primary unique-pair sets
c4_unseen_rows = te_raw[(te_raw['code'] == 4) & (~te_raw['in_O_v2'])].copy()
c5_unseen_rows = te_raw[(te_raw['code'] == 5) & (~te_raw['in_O_v2'])].copy()
c45_unseen_rows = te_raw[~te_raw['in_O_v2']].copy()
c4_all_rows = te_raw[te_raw['code'] == 4].copy()

c4_uniq, disc4 = dedup_unique_pairs(c4_unseen_rows, "Primary code=4 unseen")
c5_uniq, disc5 = dedup_unique_pairs(c5_unseen_rows, "Primary code=5 unseen")
c45_uniq, disc45 = dedup_unique_pairs(c45_unseen_rows, "Combined code=4+5 unseen")
results['discordant'] = {'code4': disc4, 'code5': disc5, 'code45': disc45}

# Evaluate Primary & Secondary tables
results['slices']['PRIMARY_code4_unseen_unique'] = evaluate_slice(c4_uniq, "PRIMARY: code=4 Unseen Unique Pairs", clustered=False)
results['slices']['PRIMARY_code5_unseen_unique'] = evaluate_slice(c5_uniq, "PRIMARY: code=5 Unseen Unique Pairs", clustered=False)
results['slices']['PRIMARY_code45_unseen_unique'] = evaluate_slice(c45_uniq, "COMBINED: code=4+5 Unseen Unique Pairs", clustered=False)

results['slices']['SECONDARY_code4_unseen_189rows_clustered'] = evaluate_slice(c4_unseen_rows, "SECONDARY: code=4 Unseen Drug-Variant Rows (Clustered)", clustered=True)
results['slices']['SECONDARY_code4_full_207rows_clustered'] = evaluate_slice(c4_all_rows, "SECONDARY: code=4 Full Drug-Variant Rows (Clustered)", clustered=True)

# Leakage-sensitivity & gene-scope slices on PRIMARY code=4 unseen unique pairs
results['slices']['SLICE_c4_Nv_le_3'] = evaluate_slice(c4_uniq[c4_uniq['N_v'] <= 3], "SLICE (code=4): N_v <= 3 (Rare in CRyPTIC)", clustered=False)
results['slices']['SLICE_c4_Nv_eq_0'] = evaluate_slice(c4_uniq[c4_uniq['N_v'] == 0], "SLICE (code=4): N_v == 0 (Absent from CRyPTIC)", clustered=False)
results['slices']['SLICE_c4_Nv_gt_3'] = evaluate_slice(c4_uniq[c4_uniq['N_v'] > 3], "SLICE (code=4): N_v > 3", clustered=False)
results['slices']['SLICE_c4_WHO_only'] = evaluate_slice(c4_uniq[c4_uniq['strictly_WHO']], "SLICE (code=4): SUPPORTING_DATASET == 'WHO' (Non-CRyPTIC)", clustered=False)
results['slices']['SLICE_c4_Core23'] = evaluate_slice(c4_uniq[c4_uniq['in_core23']], "SLICE (code=4): Core-23 Unseen", clustered=False)
results['slices']['SLICE_c4_Emerging'] = evaluate_slice(c4_uniq[~c4_uniq['in_core23']], "SLICE (code=4): Emerging-Only Unseen (20 genes)", clustered=False)

# Also WHO-only & N_v<=3 on combined code=4+5 for higher power
results['slices']['SLICE_c45_WHO_only'] = evaluate_slice(c45_uniq[c45_uniq['strictly_WHO']], "SLICE (code=4+5): SUPPORTING_DATASET == 'WHO' (Non-CRyPTIC)", clustered=False)
results['slices']['SLICE_c45_Nv_le_3'] = evaluate_slice(c45_uniq[c45_uniq['N_v'] <= 3], "SLICE (code=4+5): N_v <= 3", clustered=False)
results['slices']['SLICE_c45_Nv_gt_3'] = evaluate_slice(c45_uniq[c45_uniq['N_v'] > 3], "SLICE (code=4+5): N_v > 3", clustered=False)

# Endpoint 1A check
p4 = results['slices']['PRIMARY_code4_unseen_unique']
lgv_auc = p4['models']['Gated_Modular_ge2']['auroc']
d_dg1 = p4['deltas']['Gated_Modular_ge2_vs_BB_FARM_dG1']['obs']
d_nodg1 = p4['deltas']['Gated_Modular_ge2_vs_BB_FARM_no_dG1']['obs']
print("\n==================== ENDPOINT 1A CHECK (PRIMARY code=4 Unseen Unique) ====================")
print(f"  Gated_Modular_ge2 AUROC = {lgv_auc:.4f} (Target >= 0.85: {'PASS' if lgv_auc >= 0.85 else 'FAIL'})")
print(f"  Delta vs BB_FARM_dG1    = {d_dg1:+.4f} (Target >= +0.03: {'PASS' if d_dg1 >= 0.03 else 'FAIL'})")
print(f"  Delta vs BB_FARM_no_dG1 = {d_nodg1:+.4f} (Target >= +0.03: {'PASS' if d_nodg1 >= 0.03 else 'FAIL'})")

with open('/workspace/lineageguard/lineageguard_v/eval1a_unblinded_results.json', 'w') as f:
    json.dump(results, f, indent=2)
print("\nSaved /workspace/lineageguard/lineageguard_v/eval1a_unblinded_results.json")
