import warnings
warnings.filterwarnings('ignore')

import json, math
import duckdb
import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist
from sklearn.model_selection import StratifiedGroupKFold, LeaveOneGroupOut
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score, average_precision_score, brier_score_loss, roc_curve
import lightgbm as lgb
from Bio.Align import substitution_matrices

with open('/workspace/lineageguard/lineageguard_v/dejesus_48_genes.json') as f:
    DEJESUS = json.load(f)
ALL_48 = sorted(DEJESUS.keys())
genes_sql = ",".join(f"'{g}'" for g in ALL_48)

# 1. Recompute phylo_features_all48.parquet strictly with Blocker 2's fix:
#    - f_minor_unmixed: N_LINEAGES == 1 in BOTH numerator and denominator
#    - single global unlabeled prior f_bar_global (M = 5.0), NO gene-specific prior!
con = duckdb.connect()
con.execute("SET threads TO 8;")
con.execute("SET memory_limit = '10GB';")

q_df = con.execute("""
    SELECT SUBLINEAGE, COUNT(*) AS n_sub
    FROM '/workspace/lineageguard/.firecrawl/GENOMES.parquet'
    WHERE SUBLINEAGE IS NOT NULL
    GROUP BY SUBLINEAGE
""").df()
total_genomes = int(q_df['n_sub'].sum())
q_map = dict(zip(q_df['SUBLINEAGE'], q_df['n_sub'] / total_genomes))

sub_counts = con.execute(f"""
    SELECT
        m.GENE,
        CASE WHEN m.IS_MINOR THEN m.MINOR_MUTATION ELSE m.MUTATION END AS MUTATION,
        g.SUBLINEAGE,
        COUNT(DISTINCT m.UNIQUEID) AS n_v_s
    FROM '/workspace/lineageguard/data_g/MUTATIONS.parquet' m
    INNER JOIN '/workspace/lineageguard/.firecrawl/GENOMES.parquet' g
      ON m.UNIQUEID = g.UNIQUEID
    WHERE m.GENE IN ({genes_sql})
      AND g.SUBLINEAGE IS NOT NULL
      AND regexp_matches(CASE WHEN m.IS_MINOR THEN COALESCE(m.MINOR_MUTATION,'') ELSE COALESCE(m.MUTATION,'') END, '^[ACDEFGHIKLMNPQRSTVWY][0-9]+[ACDEFGHIKLMNPQRSTVWY]$')
      AND substr(CASE WHEN m.IS_MINOR THEN m.MINOR_MUTATION ELSE m.MUTATION END, 1, 1) != substr(CASE WHEN m.IS_MINOR THEN m.MINOR_MUTATION ELSE m.MUTATION END, length(CASE WHEN m.IS_MINOR THEN m.MINOR_MUTATION ELSE m.MUTATION END), 1)
    GROUP BY 1, 2, 3
""").df()

minor_counts = con.execute(f"""
    SELECT
        m.GENE,
        CASE WHEN m.IS_MINOR THEN m.MINOR_MUTATION ELSE m.MUTATION END AS MUTATION,
        COUNT(DISTINCT m.UNIQUEID) AS N_v,
        COUNT(DISTINCT CASE WHEN g.N_LINEAGES = 1 THEN m.UNIQUEID END) AS N_v_unmixed,
        COUNT(DISTINCT CASE WHEN m.IS_MINOR AND m.FRS >= 0.10 AND m.FRS < 0.75 AND g.N_LINEAGES = 1 THEN m.UNIQUEID END) AS n_hetero_unmixed
    FROM '/workspace/lineageguard/data_g/MUTATIONS.parquet' m
    INNER JOIN '/workspace/lineageguard/.firecrawl/GENOMES.parquet' g
      ON m.UNIQUEID = g.UNIQUEID
    WHERE m.GENE IN ({genes_sql})
      AND g.SUBLINEAGE IS NOT NULL
      AND regexp_matches(CASE WHEN m.IS_MINOR THEN COALESCE(m.MINOR_MUTATION,'') ELSE COALESCE(m.MUTATION,'') END, '^[ACDEFGHIKLMNPQRSTVWY][0-9]+[ACDEFGHIKLMNPQRSTVWY]$')
      AND substr(CASE WHEN m.IS_MINOR THEN m.MINOR_MUTATION ELSE m.MUTATION END, 1, 1) != substr(CASE WHEN m.IS_MINOR THEN m.MINOR_MUTATION ELSE m.MUTATION END, length(CASE WHEN m.IS_MINOR THEN m.MINOR_MUTATION ELSE m.MUTATION END), 1)
    GROUP BY 1, 2
""").df()

M_PRIOR = 5.0
glob_f_unm = float(minor_counts['n_hetero_unmixed'].sum() / max(minor_counts['N_v_unmixed'].sum(), 1))

eps = 1e-6
m_rar = 5
def compute_phylo_row(grp):
    counts = grp['n_v_s'].to_numpy(dtype=np.int64)
    subs = grp['SUBLINEAGE'].to_numpy()
    N = int(counts.sum())
    K = len(counts)
    p = counts / N
    cmax = float(p.max())
    H = float(-np.sum(p * np.log(p + 1e-15)))
    H_norm = H / math.log(min(N, len(q_map))) if N > 1 else 0.0
    if N >= m_rar:
        comb_N_m = math.comb(N, m_rar)
        exp_k = sum(1.0 - (math.comb(N - int(c), m_rar) / comb_N_m if (N - int(c)) >= m_rar else 0.0) for c in counts)
        rar_k5 = exp_k / m_rar
    else:
        rar_k5 = K / N
    dkl = sum(pv * math.log((pv + eps) / (q_map.get(s, eps) + eps)) for s, pv in zip(subs, p))
    return pd.Series({'K_sub': K, 'Cmax': cmax, 'H_norm': H_norm, 'rar_K5': rar_k5, 'D_KL': dkl})

phylo_df = sub_counts.groupby(['GENE', 'MUTATION'], sort=False).apply(compute_phylo_row, include_groups=False).reset_index()
phylo_df = phylo_df.merge(minor_counts, on=['GENE', 'MUTATION'], how='left')
# STRICT Blocker 2 formula: global unlabeled prior f_bar_global (M=5), N_LINEAGES==1 in both num & denom
phylo_df['f_minor_unmixed'] = (phylo_df['n_hetero_unmixed'] + M_PRIOR * glob_f_unm) / (phylo_df['N_v_unmixed'] + M_PRIOR)
phylo_df.to_parquet('/workspace/lineageguard/lineageguard_v/phylo_features_all48.parquet', index=False)

print(f"Saved phylo_features_all48.parquet: {len(phylo_df)} variants across {phylo_df['GENE'].nunique()} genes | glob_f_unm={glob_f_unm:.6f}")
etha = phylo_df[(phylo_df['GENE']=='ethA') & (phylo_df['MUTATION']=='S266R')]
print("ethA S266R verify:", etha[['N_v','N_v_unmixed','n_hetero_unmixed','Cmax','H_norm','rar_K5','D_KL','f_minor_unmixed']].to_dict('records'))

# 2. Load WHO v2 ONLY (ZERO WHO v3 OR SEALED LABELS)
HYDRO = {'I':4.5,'V':4.2,'L':3.8,'F':2.8,'C':2.5,'M':1.9,'A':1.8,'G':-0.4,'T':-0.7,'S':-0.8,
         'W':-0.9,'Y':-1.3,'P':-1.6,'H':-3.2,'E':-3.5,'Q':-3.5,'D':-3.5,'N':-3.5,'K':-3.9,'R':-4.5}
VOL = {'G':60.1,'A':88.6,'S':89.0,'C':108.5,'D':111.1,'P':112.7,'N':114.1,'T':116.1,'E':138.4,'V':140.0,
       'Q':143.8,'H':153.2,'M':162.9,'I':166.7,'L':166.7,'K':168.6,'R':173.4,'F':189.9,'Y':193.6,'W':227.8}
CHARGE = {a: 0.0 for a in HYDRO}
CHARGE.update({'K': 1.0, 'R': 1.0, 'H': 0.1, 'D': -1.0, 'E': -1.0})
B62 = substitution_matrices.load("BLOSUM62")

v2 = pd.read_parquet('/workspace/lineageguard/lineageguard_v/who_v2_with_esm2.parquet')
pdb = pd.read_parquet('/workspace/lineageguard/lineageguard_v/pdb_features_all48.parquet')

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
M0_SHRINK = 5.0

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

FEATS = {
    'B0_Prior': ['is_essential'],
    'BA_PLM': ['esm_llr', 'esm_z', 'esm_H', 'esm_logp_wt', 'esm_H_local5', 'is_essential'],
    'BB_FARM_dG1': ['esm_llr', 'esm_z', 'esm_H', 'esm_logp_wt', 'esm_H_local5',
                    'pLDDT', 'RSA', 'contact_8A', 'd_G1_fold', 'blosum62', 'd_hydro', 'd_vol', 'd_charge', 'is_essential'],
    'BB_FARM_no_dG1': ['esm_llr', 'esm_z', 'esm_H', 'esm_logp_wt', 'esm_H_local5',
                       'pLDDT', 'RSA', 'contact_8A', 'blosum62', 'd_hydro', 'd_vol', 'd_charge', 'is_essential'],
    'BC_Phi': ['Cmax', 'rar_K5', 'H_norm', 'D_KL', 'f_minor_unmixed'],
    'Full_LGV': ['esm_llr', 'esm_z', 'esm_H', 'esm_logp_wt', 'esm_H_local5',
                 'pLDDT', 'RSA', 'contact_8A', 'blosum62', 'd_hydro', 'd_vol', 'd_charge', 'is_essential',
                 'Cmax', 'rar_K5', 'H_norm', 'D_KL', 'f_minor_unmixed']
}

def spec_at_sens(y_true, y_score, target_sens=0.80):
    fpr, tpr, _ = roc_curve(y_true, y_score)
    idx = np.where(tpr >= target_sens)[0]
    return float(1.0 - fpr[idx[0]]) if len(idx) > 0 else 0.0

def run_cv(df, split_name, splits, mask_mode=None):
    """mask_mode: None | 'Nv0' | 'Nv1' (synthetic validation-fold masking)."""
    y = df['y'].to_numpy()
    oof = {m: {k: np.zeros(len(df), dtype=np.float64) for k in FEATS} for m in ('logreg', 'lgb', 'ens')}
    # Typical median sublineage q for synthetic N_v=1 D_KL = -log(q_med)
    # Better: use median singleton D_KL observed across N_v==1 variants in phylo_df!
    sing = phylo_df[phylo_df['N_v'] == 1]
    sing_dkl_med = float(sing['D_KL'].median()) if len(sing) else 3.8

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

        for name, cols in FEATS.items():
            X_tr = add_interactions(tr[cols]) if name in ('BA_PLM', 'BB_FARM_dG1', 'BB_FARM_no_dG1', 'Full_LGV') else tr[cols].copy()
            X_te = add_interactions(te[cols]) if name in ('BA_PLM', 'BB_FARM_dG1', 'BB_FARM_no_dG1', 'Full_LGV') else te[cols].copy()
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

            oof['logreg'][name][te_idx] = p_lr
            oof['lgb'][name][te_idx] = p_gb
            oof['ens'][name][te_idx] = 0.5 * p_lr + 0.5 * p_gb

    print(f"\n==================== {split_name} (mask={mask_mode}) ====================")
    summary = {}
    for mtype in ('ens', 'logreg', 'lgb'):
        print(f"  [{mtype.upper()}]")
        summary[mtype] = {}
        for name in FEATS:
            p = oof[mtype][name]
            auc = float(roc_auc_score(y, p))
            ap = float(average_precision_score(y, p))
            brier = float(brier_score_loss(y, p))
            sp80 = spec_at_sens(y, p, 0.80)
            summary[mtype][name] = {'auroc': auc, 'auprc': ap, 'brier': brier, 'spec80': sp80}
            print(f"    {name:15s}: AUROC={auc:.4f} | AUPRC={ap:.4f} | Brier={brier:.4f} | Spec@80={sp80:.4f}")
        for base in ('BB_FARM_dG1', 'BB_FARM_no_dG1'):
            d_auc = summary[mtype]['Full_LGV']['auroc'] - summary[mtype][base]['auroc']
            d_sp = summary[mtype]['Full_LGV']['spec80'] - summary[mtype][base]['spec80']
            print(f"    --> Full_LGV - {base:14s}: dAUROC={d_auc:+.4f}, dSpec@80={d_sp:+.4f}")
    return summary

pos_groups = df['GENE'] + ':' + df['POS_H37RV'].astype(str)
lpo_splits = list(StratifiedGroupKFold(n_splits=5).split(df, df['y'], groups=pos_groups))
logo_splits = list(LeaveOneGroupOut().split(df, df['y'], groups=df['GENE']))

res_lpo = run_cv(df, "WHO v2 5-Fold LPO", lpo_splits, mask_mode=None)
res_logo = run_cv(df, "WHO v2 19-Gene LOGO", logo_splits, mask_mode=None)
res_nv0 = run_cv(df, "WHO v2 5-Fold LPO SYNTHETIC MASKED N_v=0", lpo_splits, mask_mode='Nv0')
res_nv1 = run_cv(df, "WHO v2 5-Fold LPO SYNTHETIC MASKED N_v=1", lpo_splits, mask_mode='Nv1')

# Explicit STOP gate & Blocker 2 Pass/Fail evaluation
ens_lpo = res_lpo['ens']
gate_auc = ens_lpo['Full_LGV']['auroc'] >= 0.80
gate_delta_dG1 = (ens_lpo['Full_LGV']['auroc'] - ens_lpo['BB_FARM_dG1']['auroc'] >= 0.015) or (ens_lpo['Full_LGV']['spec80'] - ens_lpo['BB_FARM_dG1']['spec80'] >= 0.05)
gate_delta_nodG1 = (ens_lpo['Full_LGV']['auroc'] - ens_lpo['BB_FARM_no_dG1']['auroc'] >= 0.015) or (ens_lpo['Full_LGV']['spec80'] - ens_lpo['BB_FARM_no_dG1']['spec80'] >= 0.05)
nv0_diff = res_nv0['ens']['Full_LGV']['auroc'] - res_nv0['ens']['BB_FARM_no_dG1']['auroc']
nv1_diff = res_nv1['ens']['Full_LGV']['auroc'] - res_nv1['ens']['BB_FARM_no_dG1']['auroc']
gate_nv0 = nv0_diff >= -0.01
gate_nv1 = nv1_diff >= -0.01

print("\n================ BLOCKER 2 VERDICT ================")
print(f"  LPO Full_LGV AUROC >= 0.80:             {gate_auc} ({ens_lpo['Full_LGV']['auroc']:.4f})")
print(f"  LPO vs BB_FARM_dG1 STOP gate:           {gate_delta_dG1} (dAUC={ens_lpo['Full_LGV']['auroc']-ens_lpo['BB_FARM_dG1']['auroc']:+.4f}, dSp80={ens_lpo['Full_LGV']['spec80']-ens_lpo['BB_FARM_dG1']['spec80']:+.4f})")
print(f"  LPO vs BB_FARM_no_dG1 STOP gate:        {gate_delta_nodG1} (dAUC={ens_lpo['Full_LGV']['auroc']-ens_lpo['BB_FARM_no_dG1']['auroc']:+.4f}, dSp80={ens_lpo['Full_LGV']['spec80']-ens_lpo['BB_FARM_no_dG1']['spec80']:+.4f})")
print(f"  Synthetic N_v=0 >= BB_FARM_no_dG1-0.01: {gate_nv0} (diff={nv0_diff:+.4f})")
print(f"  Synthetic N_v=1 >= BB_FARM_no_dG1-0.01: {gate_nv1} (diff={nv1_diff:+.4f})")
all_pass = all([gate_auc, gate_delta_dG1, gate_delta_nodG1, gate_nv0, gate_nv1])
print(f"  OVERALL BLOCKER 2 PASS:                 {all_pass}")

with open('/workspace/lineageguard/lineageguard_v/blocker2_results.json', 'w') as f:
    json.dump({
        'glob_f_unm': glob_f_unm, 'lpo': res_lpo, 'logo': res_logo,
        'masked_nv0': res_nv0, 'masked_nv1': res_nv1, 'all_pass': all_pass
    }, f, indent=2)
