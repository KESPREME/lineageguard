# Step 1 (post-result reporting addition): raw Brier beside dBSS. Reads saved held-out predictions only; writes only to next_steps/.
import json, numpy as np, pandas as pd
B = '/workspace/lineageguard/al_redesign/v7/loco'
V = pd.read_csv(f'{B}/results_primary/heldout_vector_level.csv', dtype={'genome_id': str})
S = pd.read_csv(f'{B}/per_cluster_vector_scores_primary.csv'); BSR = json.load(open(f'{B}/results_primary/bs_ref.json'))
PRIM = [8, 10, 11, 12, 15]; DR = ['gentamicin', 'tobramycin', 'amikacin']
rows = []
for (d, t, g), s in V[V.y.notna()].groupby(['drug', 't', 'cluster']):
    y = s.y.values; r = dict(drug=d, t=int(t), cluster=int(g), n_dec=len(y), pos=int(y.sum()), heldout_prev=y.mean())
    for a in ['m1', 'a1', 'b']: r[f'BS_{a}'] = float(np.mean((s[f'p_{a}'].values - y) ** 2))
    br = BSR[f'{d}|{t}|{g}']; r['pihat_train'] = br['pihat_train']; r['bs_ref'] = br['bs_ref']
    pi = br['pihat_train']; r['BS_const_train_prev_heldout'] = float(np.mean((pi - y) ** 2))   # informational only; NOT a v7 reference
    r['rawd_a1_minus_m1'] = r['BS_a1'] - r['BS_m1']; r['rawd_b_minus_m1'] = r['BS_b'] - r['BS_m1']
    r['dBSS_m1_vs_a1_recomputed'] = r['rawd_a1_minus_m1'] / r['bs_ref']; r['dBSS_m1_vs_b_recomputed'] = r['rawd_b_minus_m1'] / r['bs_ref']
    rows.append(r)
R = pd.DataFrame(rows).merge(S[['drug', 't', 'cluster', 'eligible', 'BS_m1', 'BS_a1', 'BS_b', 'dBSS_m1_vs_a1', 'dBSS_m1_vs_b', 'dAUROC_m1_vs_a1']].rename(columns={'BS_m1': 'BS_m1_saved', 'BS_a1': 'BS_a1_saved', 'BS_b': 'BS_b_saved'}), on=['drug', 't', 'cluster'])
chk = {c: float(np.nanmax(np.abs(R[c] - R[c + '_saved']))) for c in ['BS_m1', 'BS_a1', 'BS_b']}
chk['dBSS_a1'] = float(np.nanmax(np.abs(R.dBSS_m1_vs_a1_recomputed - R.dBSS_m1_vs_a1))); chk['dBSS_b'] = float(np.nanmax(np.abs(R.dBSS_m1_vs_b_recomputed - R.dBSS_m1_vs_b)))
R.to_csv('raw_brier_vector_level.csv', index=False)
P = R[R.cluster.isin(PRIM)]
def clev(col):   # §5 averaging: vectors within drug, then drugs
    return {g: float(np.mean([P[(P.cluster == g) & (P.drug == d)][col].mean() for d in DR])) for g in PRIM}
cols = ['BS_m1', 'BS_a1', 'BS_b', 'rawd_a1_minus_m1', 'rawd_b_minus_m1', 'dBSS_m1_vs_a1', 'dBSS_m1_vs_b', 'dAUROC_m1_vs_a1']
C = pd.DataFrame({c: clev(c) for c in cols}); C.index.name = 'cluster'
C.loc['mean_equal'] = C.mean(); C.loc['sd'] = C.loc[PRIM].std(ddof=1)
C.to_csv('raw_brier_cluster_level_primary_set.csv')
D = P.groupby(['cluster', 'drug'])[cols].mean().reset_index(); D.to_csv('raw_brier_cluster_drug_primary_set.csv', index=False)
# drug-level over all clusters eligible on all that drug's primary vectors (as LOCO exploratory drug-level set)
DL = []
for d in DR:
    x = R[(R.drug == d) & (R.t.isin([4, 8, 16]))]; el = x.groupby('cluster').eligible.all(); cls = sorted(el[el].index)
    xc = x[x.cluster.isin(cls)].groupby('cluster')[cols].mean()
    DL.append(dict(drug=d, clusters=cls, **{c: float(xc[c].mean()) for c in cols}, n_clusters_M1_brier_worse_than_a1=int((xc.rawd_a1_minus_m1 < 0).sum())))
pd.DataFrame(DL).to_csv('raw_brier_drug_level.csv', index=False)
json.dump(dict(max_abs_diff_vs_saved=chk, primary_set_means=C.loc['mean_equal'].to_dict(), primary_set_sd=C.loc['sd'].to_dict(), drug_level=DL), open('raw_brier_summary.json', 'w'), indent=1)
pd.set_option('display.width', 250); print(chk); print(C.round(4)); print(pd.DataFrame(DL).round(4))
print(R[(R.cluster == 12) & (R.drug == 'amikacin')].T)
