import warnings
warnings.filterwarnings('ignore')

import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist
from sklearn.model_selection import StratifiedGroupKFold, LeaveOneGroupOut
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score, average_precision_score, brier_score_loss, roc_curve
import lightgbm as lgb

# Physicochemical tables
# Kyte-Doolittle hydrophobicity
HYDRO = {
    'I':4.5,'V':4.2,'L':3.8,'F':2.8,'C':2.5,'M':1.9,'A':1.8,'G':-0.4,'T':-0.7,'S':-0.8,
    'W':-0.9,'Y':-1.3,'P':-1.6,'H':-3.2,'E':-3.5,'Q':-3.5,'D':-3.5,'N':-3.5,'K':-3.9,'R':-4.5
}
# Zamyatnin residue volumes (A^3)
VOL = {
    'G':60.1,'A':88.6,'S':89.0,'C':108.5,'D':111.1,'P':112.7,'N':114.1,'T':116.1,'E':138.4,'V':140.0,
    'Q':143.8,'H':153.2,'M':162.9,'I':166.7,'L':166.7,'K':168.6,'R':173.4,'F':189.9,'Y':193.6,'W':227.8
}
# Net charge at pH 7.4
CHARGE = {a: 0.0 for a in HYDRO}
CHARGE.update({'K': 1.0, 'R': 1.0, 'H': 0.1, 'D': -1.0, 'E': -1.0})

# Standard BLOSUM62
from Bio.Align import substitution_matrices
B62 = substitution_matrices.load("BLOSUM62")

# Load precomputed tables (WHO v2 ONLY — ZERO WHO v3 OR SEALED DATA!)
v2 = pd.read_parquet('/workspace/lineageguard/lineageguard_v/who_v2_with_esm2.parquet')
pdb = pd.read_parquet('/workspace/lineageguard/lineageguard_v/pdb_features.parquet')
phylo = pd.read_parquet('/workspace/lineageguard/lineageguard_v/phylo_features.parquet')

df = v2.merge(
    pdb[['GENE', 'POS', 'pLDDT', 'RSA', 'contact_8A', 'CA_x', 'CA_y', 'CA_z']],
    left_on=['GENE', 'POS_PDB'], right_on=['GENE', 'POS'], how='left'
).merge(
    phylo[['GENE', 'MUTATION', 'N_v', 'K_sub', 'Cmax', 'H_norm', 'rar_K5', 'D_KL', 'f_minor', 'f_minor_unmixed']],
    on=['GENE', 'MUTATION'], how='left'
)

# Check missingness
print(f"Merged WHO v2 missense table: N={len(df)} (R={df['y'].sum()}, S={(df['y']==0).sum()})")
print("Missing phylo rows (variants in EFFECTS but not in MUTATIONS?):", df['Cmax'].isna().sum())
if df['Cmax'].isna().sum() > 0:
    print(df[df['Cmax'].isna()][['GENE', 'MUTATION', 'y']])
    # Impute missing phylo with neutral singleton/prior defaults
    df['Cmax'] = df['Cmax'].fillna(1.0)
    df['rar_K5'] = df['rar_K5'].fillna(1.0)
    df['H_norm'] = df['H_norm'].fillna(0.0)
    df['D_KL'] = df['D_KL'].fillna(df['D_KL'].median())
    df['f_minor'] = df['f_minor'].fillna(df['f_minor'].median())
    df['f_minor_unmixed'] = df['f_minor_unmixed'].fillna(df['f_minor_unmixed'].median())

# Physicochemical deltas
df['blosum62'] = df.apply(lambda r: float(B62[r['WT'], r['MUT']]), axis=1)
df['d_hydro'] = df.apply(lambda r: abs(HYDRO[r['MUT']] - HYDRO[r['WT']]), axis=1)
df['d_vol'] = df.apply(lambda r: abs(VOL[r['MUT']] - VOL[r['WT']]), axis=1)
df['d_charge'] = df.apply(lambda r: abs(CHARGE[r['MUT']] - CHARGE[r['WT']]), axis=1)

# Print Group Phi univariate separation on WHO v2 (R vs S)
print("\n=== Univariate feature means (WHO v2 R vs S) ===")
check_cols = ['esm_llr', 'esm_z', 'esm_H', 'pLDDT', 'RSA', 'contact_8A', 'Cmax', 'rar_K5', 'H_norm', 'D_KL', 'f_minor', 'f_minor_unmixed']
print(df.groupby('y')[check_cols].mean().T.to_string())

print("\n=== Univariate AUROC of each individual feature on WHO v2 (higher = R, or 1-AUROC if inverse) ===")
for c in check_cols:
    auc = roc_auc_score(df['y'], df[c])
    print(f"  {c:16s}: AUROC={auc:.4f} (dir={'R>S' if auc>=0.5 else 'S>R'}, |AUC-0.5|={abs(auc-0.5):.4f})")

def compute_fold_dG1(train_df, target_df, default_dist=50.0):
    """Out-of-position, training-fold-only minimum CA distance (Angstrom) to Group-1 R anchors in same gene."""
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
        mask = (a_pos != int(r['POS_PDB']))  # STRICTLY EXCLUDE SAME RESIDUE POSITION!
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

FEATS = {
    'B0_Prior': ['is_essential'],
    'BA_PLM': ['esm_llr', 'esm_z', 'esm_H', 'esm_logp_wt', 'esm_H_local5', 'is_essential'],
    'BB_FARM': ['esm_llr', 'esm_z', 'esm_H', 'esm_logp_wt', 'esm_H_local5',
                'pLDDT', 'RSA', 'contact_8A', 'd_G1_fold', 'blosum62', 'd_hydro', 'd_vol', 'd_charge', 'is_essential'],
    'BC_Phi': ['Cmax', 'rar_K5', 'H_norm', 'D_KL', 'f_minor_unmixed'],
    'Full_LGV': ['esm_llr', 'esm_z', 'esm_H', 'esm_logp_wt', 'esm_H_local5',
                 'pLDDT', 'RSA', 'contact_8A', 'd_G1_fold', 'blosum62', 'd_hydro', 'd_vol', 'd_charge', 'is_essential',
                 'Cmax', 'rar_K5', 'H_norm', 'D_KL', 'f_minor_unmixed']
}

def spec_at_sens(y_true, y_score, target_sens=0.80):
    fpr, tpr, _ = roc_curve(y_true, y_score)
    idx = np.where(tpr >= target_sens)[0]
    if len(idx) == 0:
        return 0.0
    return float(1.0 - fpr[idx[0]])

def run_cv(df, split_name, splits, model_type='logreg'):
    y = df['y'].to_numpy()
    oof = {k: np.zeros(len(df), dtype=np.float64) for k in FEATS}
    for tr_idx, te_idx in splits:
        tr = df.iloc[tr_idx].copy()
        te = df.iloc[te_idx].copy()
        # Out-of-position d_G1 strictly from training fold
        tr['d_G1_fold'] = compute_fold_dG1(tr, tr)
        te['d_G1_fold'] = compute_fold_dG1(tr, te)
        y_tr = tr['y'].to_numpy()
        for name, cols in FEATS.items():
            X_tr = add_interactions(tr[cols]) if name in ('BA_PLM', 'BB_FARM', 'Full_LGV') else tr[cols].copy()
            X_te = add_interactions(te[cols]) if name in ('BA_PLM', 'BB_FARM', 'Full_LGV') else te[cols].copy()
            if model_type in ('logreg', 'ens'):
                scaler = StandardScaler()
                Xtr_s = scaler.fit_transform(X_tr)
                Xte_s = scaler.transform(X_te)
                lr = LogisticRegression(C=0.5, max_iter=1000, class_weight='balanced', random_state=42)
                lr.fit(Xtr_s, y_tr)
                p_lr = lr.predict_proba(Xte_s)[:, 1]
            if model_type in ('lgb', 'ens'):
                gbm = lgb.LGBMClassifier(
                    max_depth=3, num_leaves=7, min_child_samples=15,
                    colsample_bytree=0.8, subsample=0.8, subsample_freq=1,
                    learning_rate=0.05, n_estimators=80, class_weight='balanced',
                    random_state=42, verbose=-1
                )
                gbm.fit(X_tr, y_tr)
                p_gb = gbm.predict_proba(X_te)[:, 1]
            if model_type == 'logreg':
                oof[name][te_idx] = p_lr
            elif model_type == 'lgb':
                oof[name][te_idx] = p_gb
            else:
                oof[name][te_idx] = 0.5 * p_lr + 0.5 * p_gb

    print(f"\n================ {split_name} [{model_type.upper()}] ================")
    for name in FEATS:
        p = oof[name]
        auc = roc_auc_score(y, p)
        ap = average_precision_score(y, p)
        brier = brier_score_loss(y, p)
        sp80 = spec_at_sens(y, p, 0.80)
        print(f"  {name:10s}: AUROC={auc:.4f} | AUPRC={ap:.4f} | Brier={brier:.4f} | Spec@80%Sens={sp80:.4f}")

    # Paired bootstrap CI (2,000 resamples) for Full_LGV vs BB_FARM
    rng = np.random.default_rng(42)
    n = len(y)
    d_aucs, d_sp80s = [], []
    for _ in range(2000):
        idx = rng.integers(0, n, size=n)
        yb = y[idx]
        if yb.min() == yb.max():
            continue
        d_aucs.append(roc_auc_score(yb, oof['Full_LGV'][idx]) - roc_auc_score(yb, oof['BB_FARM'][idx]))
        d_sp80s.append(spec_at_sens(yb, oof['Full_LGV'][idx], 0.80) - spec_at_sens(yb, oof['BB_FARM'][idx], 0.80))
    d_aucs = np.array(d_aucs)
    d_sp80s = np.array(d_sp80s)
    obs_d_auc = roc_auc_score(y, oof['Full_LGV']) - roc_auc_score(y, oof['BB_FARM'])
    obs_d_sp80 = spec_at_sens(y, oof['Full_LGV'], 0.80) - spec_at_sens(y, oof['BB_FARM'], 0.80)
    p_auc = float(np.mean(d_aucs <= 0))
    p_sp80 = float(np.mean(d_sp80s <= 0))
    print(f"  --> DELTA (Full - BB_FARM): dAUROC = {obs_d_auc:+.4f} [{np.percentile(d_aucs, 2.5):+.4f}, {np.percentile(d_aucs, 97.5):+.4f}] (p={p_auc:.4f})")
    print(f"  --> DELTA (Full - BB_FARM): dSpec@80 = {obs_d_sp80:+.4f} [{np.percentile(d_sp80s, 2.5):+.4f}, {np.percentile(d_sp80s, 97.5):+.4f}] (p={p_sp80:.4f})")
    return oof

# 1. 5-fold Leave-One-Position-Out (StratifiedGroupKFold by GENE:POS_H37RV)
pos_groups = df['GENE'] + ':' + df['POS_H37RV'].astype(str)
sgkf = StratifiedGroupKFold(n_splits=5)
lpo_splits = list(sgkf.split(df, df['y'], groups=pos_groups))

for mtype in ['logreg', 'lgb', 'ens']:
    run_cv(df, "WHO v2 5-Fold Leave-One-Position-Out (LPO)", lpo_splits, model_type=mtype)

# 2. Strict Leave-One-Gene-Out (LOGO)
logo = LeaveOneGroupOut()
logo_splits = list(logo.split(df, df['y'], groups=df['GENE']))
for mtype in ['logreg', 'lgb', 'ens']:
    oof_logo = run_cv(df, "WHO v2 Leave-One-Gene-Out (LOGO, pooled OOF)", logo_splits, model_type=mtype)

# 3. Inspect ethA S266R predicted probability when trained on full WHO v2 (Baseline B vs Full_LGV)
print("\n=== ethA S266R WHO-v2-trained predicted P(R) ===")
etha_pdb = pdb[(pdb['GENE']=='ethA') & (pdb['POS']==266)].iloc[0]
etha_ph = phylo[(phylo['GENE']=='ethA') & (phylo['MUTATION']=='S266R')].iloc[0]
etha_row = pd.DataFrame([{
    'GENE': 'ethA', 'MUTATION': 'S266R', 'POS_PDB': 266, 'is_essential': 0,
    'esm_llr': 1.456246, 'esm_z': 1.736991, 'esm_H': 2.024881, 'esm_logp_wt': -2.507515, 'esm_H_local5': 1.925430,
    'pLDDT': float(etha_pdb['pLDDT']), 'RSA': float(etha_pdb['RSA']), 'contact_8A': int(etha_pdb['contact_8A']),
    'CA_x': float(etha_pdb['CA_x']), 'CA_y': float(etha_pdb['CA_y']), 'CA_z': float(etha_pdb['CA_z']),
    'blosum62': float(B62['S', 'R']), 'd_hydro': abs(HYDRO['R'] - HYDRO['S']),
    'd_vol': abs(VOL['R'] - VOL['S']), 'd_charge': abs(CHARGE['R'] - CHARGE['S']),
    'Cmax': float(etha_ph['Cmax']), 'rar_K5': float(etha_ph['rar_K5']),
    'H_norm': float(etha_ph['H_norm']), 'D_KL': float(etha_ph['D_KL']),
    'f_minor_unmixed': float(etha_ph['f_minor_unmixed'])
}])

df_full = df.copy()
df_full['d_G1_fold'] = compute_fold_dG1(df_full, df_full)
etha_row['d_G1_fold'] = compute_fold_dG1(df_full, etha_row)

for name in ['BA_PLM', 'BB_FARM', 'BC_Phi', 'Full_LGV']:
    cols = FEATS[name]
    Xtr = add_interactions(df_full[cols]) if name != 'BC_Phi' else df_full[cols].copy()
    Xte = add_interactions(etha_row[cols]) if name != 'BC_Phi' else etha_row[cols].copy()
    sc = StandardScaler()
    lr = LogisticRegression(C=0.5, max_iter=1000, class_weight='balanced', random_state=42)
    lr.fit(sc.fit_transform(Xtr), df_full['y'])
    gbm = lgb.LGBMClassifier(max_depth=3, num_leaves=7, min_child_samples=15, colsample_bytree=0.8,
                             subsample=0.8, subsample_freq=1, learning_rate=0.05, n_estimators=80,
                             class_weight='balanced', random_state=42, verbose=-1)
    gbm.fit(Xtr, df_full['y'])
    p_lr = lr.predict_proba(sc.transform(Xte))[0, 1]
    p_gb = gbm.predict_proba(Xte)[0, 1]
    print(f"  ethA S266R P(R) [{name:10s}]: LogReg={p_lr:.4f} | LightGBM={p_gb:.4f} | Ens={0.5*(p_lr+p_gb):.4f}")
