# Step 2c: evaluate committee (a) and reference (c) vs M1 (descriptive; no p-value / CI). BS_ref from saved bs_ref.json files.
import sys, json, numpy as np, pandas as pd
from sklearn.metrics import roc_auc_score
B = '/workspace/lineageguard/al_redesign/v7/loco'; PRIM = [8, 10, 11, 12, 15]; DR = ['gentamicin', 'tobramycin', 'amikacin']
F = sys.argv[1] if len(sys.argv) > 1 else 'committee_heldout_predictions.csv'
C = pd.read_csv(F, dtype={'genome_id': str})
VP = pd.read_csv(f'{B}/results_primary/heldout_vector_level.csv', dtype={'genome_id': str}); VD = pd.read_csv(f'{B}/results_descriptive/heldout_vector_level.csv', dtype={'genome_id': str})
BSR = {**json.load(open(f'{B}/results_descriptive/bs_ref.json')), **json.load(open(f'{B}/results_primary/bs_ref.json'))}
E = pd.read_csv(f'{B}/eligibility_table.csv'); ED = pd.read_csv(f'{B}/per_cluster_vector_scores_descriptive.csv')
VEC = [('gentamicin', 4, VP), ('gentamicin', 8, VP), ('tobramycin', 4, VP), ('tobramycin', 8, VP), ('amikacin', 16, VP), ('gentamicin', 16, VD), ('tobramycin', 16, VD), ('amikacin', 64, VD)]
def auc(y, p): return float(roc_auc_score(y, p)) if 0 < y.sum() < len(y) else np.nan
rows = []
for d, t, V in VEC:
    x = V[(V.drug == d) & (V.t == t) & V.y.notna()]
    pa = C[(C.arm == 'a') & (C.drug == d) & (C.t == t)].set_index('genome_id').p; pc = C[(C.arm == 'c') & (C.drug == d)].set_index('genome_id').p
    for g, s in x.groupby('cluster'):
        y = s.y.values; ref = BSR[f'{d}|{t}|{g}']['bs_ref']
        el = E[(E.drug == d) & (E.t == t) & (E.cluster == g)].eligible; el = bool(el.iloc[0]) if len(el) else bool(ED[(ED.drug == d) & (ED.t == t) & (ED.cluster == g)].eligible.iloc[0])
        P = dict(m1=s.p_m1.values, a1=s.p_a1.values, b=s.p_b.values, a=pa.loc[s.genome_id].values, c=pc.loc[s.genome_id].values)
        r = dict(drug=d, t=t, cluster=g, role='primary' if t in (4, 8) or (d == 'amikacin' and t == 16) else 'old_CLSI', eligible=el, n_dec=len(y), pos=int(y.sum()), bs_ref=ref)
        for a, p in P.items(): r[f'AUC_{a}'] = auc(y, p); r[f'BS_{a}'] = float(np.mean((p - y) ** 2))
        for a in ['a', 'c', 'a1']:
            r[f'dAUROC_m1_vs_{a}'] = r['AUC_m1'] - r[f'AUC_{a}']; r[f'dBSS_m1_vs_{a}'] = (r[f'BS_{a}'] - r['BS_m1']) / ref; r[f'rawd_{a}_minus_m1'] = r[f'BS_{a}'] - r['BS_m1']
        r['dAUROC_a_vs_a1'] = r['AUC_a'] - r['AUC_a1']; r['dBSS_a_vs_a1'] = (r['BS_a1'] - r['BS_a']) / ref
        rows.append(r)
S = pd.DataFrame(rows); S.to_csv('committee_ac_vector_scores.csv', index=False)
cols = ['dAUROC_m1_vs_a', 'dBSS_m1_vs_a', 'rawd_a_minus_m1', 'dAUROC_m1_vs_c', 'dBSS_m1_vs_c', 'rawd_c_minus_m1', 'dAUROC_a_vs_a1', 'dBSS_a_vs_a1', 'dAUROC_m1_vs_a1', 'dBSS_m1_vs_a1']
out = {}
for role in ['primary', 'old_CLSI']:
    P = S[(S.role == role) & S.cluster.isin(PRIM)]
    CLv = pd.DataFrame({c: {g: float(np.mean([P[(P.cluster == g) & (P.drug == d)][c].mean() for d in DR if len(P[(P.cluster == g) & (P.drug == d)])])) for g in PRIM} for c in cols})
    CLv.index.name = 'cluster'; CLv.loc['mean_equal'] = CLv.loc[PRIM].mean(); CLv.loc['sd'] = CLv.loc[PRIM].std(ddof=1)
    CLv.to_csv(f'committee_ac_cluster_level_{role}_primaryset.csv'); out[role] = CLv.round(5).to_dict()
# drug level over eligible clusters (vectors as listed), descriptive
DL = S[S.eligible].groupby(['role', 'drug', 't'])[['AUC_m1', 'AUC_a', 'AUC_c', 'AUC_a1', 'BS_m1', 'BS_a', 'BS_c', 'BS_a1', 'dAUROC_m1_vs_a', 'dBSS_m1_vs_a', 'dAUROC_m1_vs_c', 'dBSS_m1_vs_c']].mean()
DL['n_eligible_clusters'] = S[S.eligible].groupby(['role', 'drug', 't']).size(); DL.to_csv('committee_ac_vector_means_eligible.csv')
json.dump(out, open('committee_ac_summary.json', 'w'), indent=1)
pd.set_option('display.width', 250); pd.set_option('display.max_columns', 30)
for role in ['primary', 'old_CLSI']: print(role); print(pd.read_csv(f'committee_ac_cluster_level_{role}_primaryset.csv').round(4).to_string())
print(DL.round(4).to_string())
