# Evaluate v8 EXPLORATORY prototype vs saved v7 arms. Raw Brier diffs = comparator - model (positive favours model); dAUROC = model - comparator.
import json, math, pickle, sys
import numpy as np, pandas as pd
from sklearn.metrics import roc_auc_score
sys.path.insert(0, '/workspace/lineageguard/al_redesign/v7/v8_dev'); sys.path.insert(0, '/workspace/lineageguard/al_redesign/v7/aft_lgb')
from cs_obj import em_prior_shift, mask
from aft_obj import nll_gh
B = '/workspace/lineageguard/al_redesign/v7'; R = f'{B}/v8_dev/results'
OUTR = f'{B}/v8_dev/results_round2' if len(sys.argv) > 1 and sys.argv[1] == 'r2' else R
V = pd.read_csv(f'{B}/loco/results_primary/heldout_vector_level.csv', dtype={'genome_id': str})
CM = pd.read_csv(f'{B}/loco/next_steps/committee_heldout_predictions.csv', dtype={'genome_id': str}); CM = CM[CM.arm == 'a']
BSR = json.load(open(f'{B}/loco/results_primary/bs_ref.json'))
E = pd.read_csv(f'{B}/loco/eligibility_table.csv'); E = E[E.role == 'primary']
fin = pickle.load(open(f'{R}/final_predictions.pkl', 'rb')) + (pickle.load(open(f'{B}/v8_dev/results_round2/final_predictions.pkl', 'rb')) if len(sys.argv) > 1 and sys.argv[1] == 'r2' else [])
VEC = [('gentamicin', 4), ('gentamicin', 8), ('tobramycin', 4), ('tobramycin', 8), ('amikacin', 16)]; DR = ['gentamicin', 'tobramycin', 'amikacin']; PRIM = [8, 10, 11, 12, 15]
def em_bin(p, pi_s, iters=1000, tol=1e-8):
    P = np.c_[1 - p, p]; A, pt, it = em_prior_shift(P, np.array([1 - pi_s, pi_s]), iters, tol); return A[:, 1], pt[1]
rows = []; nll_rows = []; emlog = []
for a, o in fin:
    arm, d, g = a[0], a[1], a[2]
    P = o['P']; clo = o['clo']; prior = o['prior_src']
    PA, pt, it = em_prior_shift(P, prior); emlog.append(dict(arm=arm, drug=d, cluster=g, iters=it, src_prior=prior.round(4).tolist(), tgt_prior=pt.round(4).tolist(), edges=o['chi'][:-1].tolist()))
    # held-out NLL on rows representable exactly on the training cells (interval = union of cells)
    Mx = mask(o['lo'], o['hi'], o['clo'], o['chi']); exact = np.isclose((Mx * (o['chi'] - o['clo'] if False else 1)).sum(1), Mx.sum(1))
    lo_ok = np.isin(o['lo'], np.r_[-np.inf, o['chi']]) & np.isin(o['hi'], np.r_[o['chi'], np.inf])
    for nm, PP in ([(arm, P), (arm + '+EM', PA)] if arm in ('cs', 'po') else [(arm, P)]):
        nll = -np.log(np.clip((PP * Mx).sum(1), 1e-300, None))
        nll_rows.append(pd.DataFrame(dict(arm=nm, drug=d, cluster=g, genome_id=o['genome_id'], nll=nll, representable=lo_ok)))
    for t in [4, 8, 16]:
        if (d, t) not in VEC: continue
        c = math.log2(t) - 1; sel = clo >= c - 1e-9
        if not np.isclose(clo[sel].min(), c): print('WARN threshold not on training edge', arm, d, g, t, clo[sel].min())
        for nm, PP in ([(arm, P), (arm + '+EM', PA)] if arm in ('cs', 'po') else [(arm, P)]):
            rows.append(pd.DataFrame(dict(arm=nm, drug=d, t=t, cluster=g, genome_id=o['genome_id'], p=PP[:, sel].sum(1))))
M2 = pd.concat(rows); NLL = pd.concat(nll_rows)
W = V[['genome_id', 'cluster', 'drug', 't', 'y', 'lo', 'hi', 'T', 'sigma', 'family', 'p_m1', 'p_a1', 'p_b']].copy()
for nm in M2.arm.unique():
    W = W.merge(M2[M2.arm == nm][['genome_id', 'drug', 't', 'cluster', 'p']].rename(columns={'p': f'p_{nm}'}), on=['genome_id', 'drug', 't', 'cluster'], how='left')
W = W.merge(CM[['genome_id', 'drug', 't', 'cluster', 'p']].rename(columns={'p': 'p_a'}), on=['genome_id', 'drug', 't', 'cluster'], how='left')
# binary EM for a1 and committee (a): batch = held-out rows with an MIC for the drug (same batch as M2 EM); source prior = decidable training prevalence
W['p_a1+EM'] = np.nan; W['p_a+EM'] = np.nan
for (d, t, g), s in W.groupby(['drug', 't', 'cluster']):
    pi = BSR[f'{d}|{t}|{g}']['pihat_train']
    for c in ['a1', 'a']:
        if s[f'p_{c}'].notna().all():
            q, pt = em_bin(s[f'p_{c}'].values, pi); W.loc[s.index, f'p_{c}+EM'] = q; emlog.append(dict(arm=c + '+EM', drug=d, t=int(t), cluster=int(g), src=pi, tgt=pt))
W.to_csv(f'{OUTR}/heldout_vector_level_v8.csv', index=False)
R2 = ['cs-bp', 'cs-sel', 'cs-bp-sel'] if len(sys.argv) > 1 and sys.argv[1] == 'r2' else []
ARMS = ['m1', 'a1', 'b', 'a', 'cs', 'po', 'cs+EM', 'po+EM', 'a1+EM', 'a+EM'] + R2
assert W[[f'p_{x}' for x in ARMS]].notna().all().all(), W[[f'p_{x}' for x in ARMS]].isna().sum()
S = []
for (d, t, g), s in W[W.y.notna()].groupby(['drug', 't', 'cluster']):
    el = bool(E[(E.drug == d) & (E.t == t) & (E.cluster == g)].eligible.iloc[0]); r = dict(drug=d, t=int(t), cluster=int(g), n=len(s), pos=int(s.y.sum()), eligible=el)
    for x in ARMS:
        r[f'BS_{x}'] = float(((s[f'p_{x}'] - s.y) ** 2).mean())
        r[f'AUC_{x}'] = float(roc_auc_score(s.y, s[f'p_{x}'])) if 0 < s.y.sum() < len(s) else np.nan
    S.append(r)
S = pd.DataFrame(S); S.to_csv(f'{OUTR}/vector_scores.csv', index=False)
NEW = ['cs', 'po', 'cs+EM', 'po+EM'] + R2; COMP = ['a1', 'b', 'a', 'm1', 'a1+EM', 'a+EM']
def prim_level(col):
    P = S[S.cluster.isin(PRIM)]; return {g: float(np.mean([P[(P.cluster == g) & (P.drug == d)][col].mean() for d in DR])) for g in PRIM}
out = {'primary_set': {}, 'drug_level': {}, 'per_vector_pooled_eligible': {}}
for m in NEW:
    for c in COMP:
        S[f'rb_{c}_minus_{m}'] = S[f'BS_{c}'] - S[f'BS_{m}']; S[f'dauc_{m}_minus_{c}'] = S[f'AUC_{m}'] - S[f'AUC_{c}']
        pb = prim_level(f'rb_{c}_minus_{m}'); pa = prim_level(f'dauc_{m}_minus_{c}')
        out['primary_set'][f'{m} vs {c}'] = dict(raw_brier_mean=float(np.mean(list(pb.values()))), raw_brier_sd=float(np.std(list(pb.values()), ddof=1)), per_cluster=pb,
                                                 n_clusters_favouring_model=int(sum(v > 0 for v in pb.values())), dAUROC_mean=float(np.mean(list(pa.values()))))
        for d in DR:
            x = S[S.drug == d]; el = x.groupby('cluster').eligible.all(); cls = sorted(el[el].index); xc = x[x.cluster.isin(cls)].groupby('cluster')[[f'rb_{c}_minus_{m}', f'dauc_{m}_minus_{c}']].mean()
            out['drug_level'][f'{d} | {m} vs {c}'] = dict(clusters=[int(v) for v in cls], raw_brier_mean=float(xc.iloc[:, 0].mean()), n_fav=int((xc.iloc[:, 0] > 0).sum()), dAUROC_mean=float(xc.iloc[:, 1].mean()))
S.to_csv(f'{OUTR}/vector_scores.csv', index=False)
for x in ARMS:
    out.setdefault('primary_set_mean_brier', {})[x] = float(np.mean(list(prim_level(f'BS_{x}').values())))
    out.setdefault('primary_set_mean_auc', {})[x] = float(np.mean(list(prim_level(f'AUC_{x}').values())))
# tobramycin mass at 4 and coherence
tb = W[W.drug == 'tobramycin'].pivot_table(index=['genome_id', 'cluster'], columns='t', values=[f'p_{x}' for x in ARMS] + ['y'])
el7 = [8, 10, 11, 12, 13, 14, 15]; tb = tb[tb.index.get_level_values(1).isin(el7)]
dec = tb[('y', 4)].notna() & tb[('y', 8)].notna()
out['tob_mass_at_4'] = {'observed': float((tb[('y', 4)] - tb[('y', 8)])[dec].mean()), **{x: float((tb[(f'p_{x}', 4)] - tb[(f'p_{x}', 8)])[dec].mean()) for x in ARMS}}
out['tob_noncoherent_frac_p8_gt_p4'] = {x: float((tb[(f'p_{x}', 8)] > tb[(f'p_{x}', 4)] + 1e-12).mean()) for x in ARMS}
gm = W[W.drug == 'gentamicin'].pivot_table(index=['genome_id', 'cluster'], columns='t', values=[f'p_{x}' for x in ARMS])
out['gen_noncoherent_frac_p8_gt_p4'] = {x: float((gm[(f'p_{x}', 8)] > gm[(f'p_{x}', 4)] + 1e-12).mean()) for x in ARMS}
# cluster 12 amikacin
c12 = W[(W.drug == 'amikacin') & (W.t == 16) & (W.cluster == 12) & W.y.notna()]
out['c12_amk16'] = {x: dict(mean_p=float(c12[f'p_{x}'].mean()), BS=float(((c12[f'p_{x}'] - c12.y) ** 2).mean())) for x in ARMS}; out['c12_amk16']['observed'] = float(c12.y.mean())
# held-out interval NLL (rows exactly representable on the training cells), M1 vs M2 on the same rows
m1n = []
for (d, g), s in W.drop_duplicates(['genome_id', 'drug']).groupby(['drug', 'cluster']):
    nl = [nll_gh(np.array([T]), np.array([lo]), np.array([hi]), sg, fm)[0][0] for T, lo, hi, sg, fm in zip(s['T'], s.lo, s.hi, s.sigma, s.family)]
    m1n.append(pd.DataFrame(dict(drug=d, cluster=g, genome_id=s.genome_id.values, nll_m1=nl)))
m1n = pd.concat(m1n)
NL = NLL[NLL.representable].pivot_table(index=['drug', 'cluster', 'genome_id'], columns='arm', values='nll').reset_index().merge(m1n, on=['drug', 'cluster', 'genome_id'])
out['heldout_nll_representable_rows'] = {d: dict(n=int((NL.drug == d).sum()), **{c: float(NL[NL.drug == d][c].mean()) for c in ['nll_m1', 'cs', 'po', 'cs+EM', 'po+EM'] + R2}) for d in DR}
pd.DataFrame(emlog).to_csv(f'{OUTR}/em_log.csv', index=False)
json.dump(out, open(f'{OUTR}/summary.json', 'w'), indent=1, default=float)
pd.set_option('display.width', 250)
print(json.dumps({k: out[k] for k in ['primary_set_mean_brier', 'primary_set_mean_auc', 'tob_mass_at_4', 'tob_noncoherent_frac_p8_gt_p4', 'c12_amk16', 'heldout_nll_representable_rows']}, indent=1))
for k, v in out['primary_set'].items(): print('PRIM', k, round(v['raw_brier_mean'], 4), 'sd', round(v['raw_brier_sd'], 4), 'fav', v['n_clusters_favouring_model'], 'dAUC', round(v['dAUROC_mean'], 4), {g: round(x, 4) for g, x in v['per_cluster'].items()})
for k, v in out['drug_level'].items(): print('DRUG', k, round(v['raw_brier_mean'], 4), 'fav', v['n_fav'], '/', len(v['clusters']), 'dAUC', round(v['dAUROC_mean'], 4))
