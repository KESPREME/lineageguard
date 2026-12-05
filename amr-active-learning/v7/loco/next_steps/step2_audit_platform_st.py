# Step 2 (pre-specified secondaries, descriptive; choices in DEVIATIONS D5): amikacin audit items 3-5, platform tables, per-ST tables, Cramer's V.
# Reads saved held-out predictions + metadata columns genome_id, antibiotic, measurement_unit, measurement_value, laboratory_typing_method, laboratory_typing_platform, ST.
import json, numpy as np, pandas as pd
from sklearn.metrics import roc_auc_score
from scipy.stats import chi2_contingency
BASE = '/workspace/lineageguard/al_redesign'; B = f'{BASE}/v7/loco'
PRIM = [8, 10, 11, 12, 15]
VP = pd.read_csv(f'{B}/results_primary/heldout_vector_level.csv', dtype={'genome_id': str})
VD = pd.read_csv(f'{B}/results_descriptive/heldout_vector_level.csv', dtype={'genome_id': str})
LAB = pd.read_csv(f'{B}/data/mic_intervals_eval2259.csv', dtype={'genome_id': str}).merge(pd.read_csv(f'{B}/data/clusters.csv', dtype={'genome_id': str}), on='genome_id')
keep = set(LAB.genome_id)
cols = ['genome_id', 'antibiotic', 'measurement_unit', 'measurement_value', 'laboratory_typing_method', 'laboratory_typing_platform', 'ST']
m = pd.read_csv(f'{BASE}/data/AMR_prediction/metadata/metadata_Klebsiella_pneumoniae_checkm.tsv', sep='\t', dtype=str, usecols=cols)
assert set(m.columns) == set(cols)
m = m[m.genome_id.isin(keep)]
ST = m.groupby('genome_id').ST.agg(lambda s: s.dropna().mode().iloc[0] if s.notna().any() else 'missing')
mm = m[(m.measurement_unit == 'mg/L') & m.measurement_value.notna() & ~m.laboratory_typing_method.fillna('').str.contains('disk', case=False)]
def plat(s):
    v = set(s.dropna().str.strip()) - {''}
    return 'unknown' if not v else (v.pop() if len(v) == 1 else 'multiple')
PL = mm.groupby(['antibiotic', 'genome_id']).laboratory_typing_platform.agg(plat)
def add_cov(V):
    V = V.copy(); V['platform'] = [PL.get((d, g), 'unknown') for d, g in zip(V.drug, V.genome_id)]; V['ST'] = V.genome_id.map(ST).fillna('missing'); return V
VP = add_cov(VP); VD = add_cov(VD)
def auc(y, p): return float(roc_auc_score(y, p)) if 0 < y.sum() < len(y) else np.nan
def bs(y, p): return float(np.mean((p - y) ** 2))
out = {}
# ---------- audit items 3-5: amikacin t = 8 ----------
A = VD[(VD.drug == 'amikacin') & (VD.t == 8)].copy(); A['strad'] = A.y.isna()
def bounds(s, comp):
    p1 = s.p_m1.values; p2 = s[f'p_{comp}'].values; y = s.y.values; N = len(s)
    d0 = p1 ** 2 - p2 ** 2; d1 = (p2 - p1) * (2 - p1 - p2)
    dec = ~np.isnan(y); fixed = np.where(y[dec] == 1, d1[dec], d0[dec]).sum()
    lo = (fixed + np.minimum(d0, d1)[~dec].sum()) / N; hi = (fixed + np.maximum(d0, d1)[~dec].sum()) / N
    width = 2 / N * np.abs(p1 - p2)[~dec].sum()
    assert abs((hi - lo) - width) < 1e-12
    return dict(N=N, n_straddle=int((~dec).sum()), n_dec=int(dec.sum()), dec_only_BSdiff_M1_minus_comp=float(fixed / dec.sum()) if dec.sum() else np.nan,
                lower_BSdiff_M1_minus_comp=float(lo), upper_BSdiff_M1_minus_comp=float(hi), width=float(width))
I3 = []
for g, s in list(A.groupby('cluster')) + [('pooled_all9', A), ('pooled_primary5', A[A.cluster.isin(PRIM)])]:
    for comp in ['a1', 'b']: I3.append(dict(cluster=g, comparator=comp, **bounds(s, comp)))
I3 = pd.DataFrame(I3); I3.to_csv('audit_item3_brier_bounds_amk8.csv', index=False); out['item3'] = I3.to_dict('records')
# item 1 recap (decidability map) for context
dm_c = A.groupby('cluster').strad.agg(['size', 'mean']).rename(columns={'size': 'n', 'mean': 'share_undecidable'})
dm_p = A.groupby('platform').strad.agg(['size', 'mean']).rename(columns={'size': 'n', 'mean': 'share_undecidable'})
dm_c.to_csv('audit_item1_decidability_by_cluster_amk8.csv'); dm_p.to_csv('audit_item1_decidability_by_platform_amk8.csv')
# item 4: resolving stratum
I4 = []
for g in sorted(A.cluster.unique()):
    tr = A[A.cluster != g]; sh = tr.groupby('platform').strad.apply(lambda s: 1 - s.mean())
    res_pl = sorted([p for p, v in sh.items() if p not in ('unknown', 'multiple') and v >= 0.90])
    h = A[(A.cluster == g) & A.platform.isin(res_pl) & ~A.strad]; y = h.y.values
    r = dict(cluster=int(g), resolving_platforms=';'.join(res_pl) or 'none', train_decidable_share={k: round(float(v), 4) for k, v in sh.items()},
             n_heldout_rows_resolving=int((A.cluster.eq(g) & A.platform.isin(res_pl)).sum()), n_dec=len(h), pos=int(np.nansum(y)), neg=int(len(y) - np.nansum(y)))
    r['eligible_10_10'] = bool(r['pos'] >= 10 and r['neg'] >= 10)
    for a in ['m1', 'a1', 'b']:
        r[f'AUC_{a}'] = auc(y, h[f'p_{a}'].values) if len(h) else np.nan; r[f'BS_{a}'] = bs(y, h[f'p_{a}'].values) if len(h) else np.nan
    I4.append(r)
I4 = pd.DataFrame(I4); I4.to_csv('audit_item4_resolving_stratum_amk8.csv', index=False); out['item4'] = I4.to_dict('records')
# item 5: approximate AUROC sweep bounds
def sweep(s):
    y0 = s.y.values.copy(); st = np.isnan(y0); p1 = s.p_m1.values; p2 = s.p_a1.values
    comps = [np.zeros(st.sum()), np.ones(st.sum())]
    for sc in (p1[st], p2[st]):
        for c in np.unique(sc): comps.append((sc >= c).astype(float))
    A1, A2, DD = [], [], []
    for cmp in comps:
        y = y0.copy(); y[st] = cmp
        if 0 < y.sum() < len(y):
            a1 = roc_auc_score(y, p1); a2 = roc_auc_score(y, p2); A1.append(a1); A2.append(a2); DD.append(a1 - a2)
    yd = ~st
    return dict(n=len(s), n_straddle=int(st.sum()), n_completions=len(A1), AUC_m1_dec=auc(y0[yd], p1[yd]), AUC_a1_dec=auc(y0[yd], p2[yd]),
                AUC_m1_min=min(A1), AUC_m1_max=max(A1), AUC_a1_min=min(A2), AUC_a1_max=max(A2), dAUROC_min=min(DD), dAUROC_max=max(DD))
I5 = [dict(cluster=g, **sweep(s)) for g, s in list(A.groupby('cluster')) + [('pooled_all9', A)] if s.y.notna().any()]
I5 = pd.DataFrame(I5); I5.to_csv('audit_item5_auroc_sweep_bounds_amk8.csv', index=False); out['item5'] = I5.to_dict('records')
# ---------- platform-stratified metrics ----------
VEC = [('gentamicin', 4, VP), ('gentamicin', 8, VP), ('tobramycin', 4, VP), ('tobramycin', 8, VP), ('amikacin', 16, VP), ('amikacin', 8, VD)]
PT, STT, DEC = [], [], []
for d, t, V in VEC:
    x = V[(V.drug == d) & (V.t == t)]
    for p, s in x.groupby('platform'): DEC.append(dict(drug=d, t=t, platform=p, n=len(s), share_decidable=float(s.y.notna().mean())))
    x = x[x.y.notna()]
    for p, s in x.groupby('platform'):
        y = s.y.values; r = dict(drug=d, t=t, platform=p, n_dec=len(s), pos=int(y.sum()), clusters=int(s.cluster.nunique()))
        for a in ['m1', 'a1', 'b']: r[f'AUC_{a}'] = auc(y, s[f'p_{a}'].values); r[f'BS_{a}'] = bs(y, s[f'p_{a}'].values)
        PT.append(r)
    for stv, s in x.groupby('ST'):
        y = s.y.values; r = dict(drug=d, t=t, ST=stv, n_dec=len(s), pos=int(y.sum()), clusters=';'.join(map(str, sorted(s.cluster.unique()))))
        for a in ['m1', 'a1', 'b']:
            p = s[f'p_{a}'].values; r[f'BS_{a}'] = bs(y, p); r[f'err_{a}'] = float(np.mean((p >= 0.5) != (y == 1)))
        r['mean_p_minus_y_m1'] = float(np.mean(s.p_m1.values - y)); r['mean_p_minus_y_a1'] = float(np.mean(s.p_a1.values - y)); STT.append(r)
pd.DataFrame(PT).to_csv('platform_stratified_metrics.csv', index=False); pd.DataFrame(DEC).to_csv('platform_decidability.csv', index=False)
pd.DataFrame(STT).to_csv('per_ST_error_tables.csv', index=False)
# ---------- panel bound x cluster Cramer's V ----------
CV = []
for d in ['gentamicin', 'tobramycin', 'amikacin']:
    x = LAB[LAB.drug == d]; cat = np.where(x.kind == 'exact', 'exact', x.kind + '_' + x.k_stated.astype(int).astype(str))
    tab = pd.crosstab(cat, x.cluster); chi2 = chi2_contingency(tab, correction=False)[0]; n = tab.values.sum(); k = min(tab.shape) - 1
    CV.append(dict(drug=d, n=int(n), n_categories=tab.shape[0], cramers_v=float(np.sqrt(chi2 / (n * k)))))
    tab.to_csv(f'panel_bound_by_cluster_{d}.csv')
pd.DataFrame(CV).to_csv('panel_bound_cluster_cramers_v.csv', index=False); out['cramers_v'] = CV
json.dump(out, open('step2_summary.json', 'w'), indent=1, default=str)
pd.set_option('display.width', 250); pd.set_option('display.max_columns', 30)
print(dm_c.round(3).T); print(dm_p.round(3)); print(I3.round(4).to_string()); print(I4.drop(columns='train_decidable_share').round(4).to_string()); print(I4.train_decidable_share.iloc[0])
print(I5.round(4).to_string()); print(pd.DataFrame(CV).round(3))
