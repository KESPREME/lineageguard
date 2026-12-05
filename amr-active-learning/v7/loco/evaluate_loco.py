# LOCO descriptive evaluation. Eligibility was fixed beforehand (eligibility_summary.json, G' = 5 < 6 -> S2: no formal test of claims A/B).
import os, sys, json, math, hashlib
import numpy as np, pandas as pd
from sklearn.metrics import roc_auc_score
from scipy.optimize import minimize, minimize_scalar
BASE = '/workspace/lineageguard/al_redesign'; os.chdir(BASE); sys.path.insert(0, BASE + '/v7/aft_lgb')
from aft_obj import nll_gh
MODE = sys.argv[1] if len(sys.argv) > 1 else 'primary'
R = f'v7/loco/results_{MODE}'; OUT = 'v7/loco'
E = pd.read_csv(f'{OUT}/eligibility_table.csv'); ES = json.load(open(f'{OUT}/eligibility_summary.json'))
V = pd.read_csv(f'{R}/heldout_vector_level.csv', dtype={'genome_id': str}); BSR = json.load(open(f'{R}/bs_ref.json'))
SIZES = pd.read_csv(f'{OUT}/data/clusters.csv', dtype={'genome_id': str}).cluster.value_counts()
ARMS = ['m1', 'a1', 'b'] + (['m1_meanp', 'bN', 'bstated', 'm1lin', 'm1cal', 'bcal'] if MODE == 'primary' else [])
SCORE = {'m1': 'T', 'a1': 'm_a1', 'b': 'yhat_b'}   # ranking scores (monotone in p)
def brier(p, y): return float(np.mean((p - y) ** 2))
rows = []
for (d, t, g), s in V.groupby(['drug', 't', 'cluster']):
    s = s[s.y.notna()]; y = s.y.values; el = E[(E.drug == d) & (E.t == t) & (E.cluster == g)]
    r = dict(drug=d, t=t, cluster=g, n_dec=len(s), pos=int(y.sum()), neg=int((1 - y).sum()), eligible=bool(el.eligible.iloc[0]), role=el.role.iloc[0], **{k: v for k, v in BSR[f'{d}|{t}|{g}'].items()})
    assert r['bs_ref'] > 0
    for a in ARMS:
        p = s[f'p_{a}'].values; r[f'BS_{a}'] = brier(p, y)
        sc = s[SCORE[a]].values if a in SCORE else p
        r[f'AUC_{a}'] = float(roc_auc_score(y, sc)) if 0 < y.sum() < len(y) else np.nan
    rows.append(r)
S = pd.DataFrame(rows)
def contrast(S, a, b):
    return S[f'AUC_{a}'] - S[f'AUC_{b}'], (S[f'BS_{b}'] - S[f'BS_{a}']) / S.bs_ref
CONTRASTS = [('m1', 'a1'), ('m1', 'b')] + ([('m1_meanp', 'a1'), ('m1', 'bN'), ('m1', 'bstated'), ('m1cal', 'a1'), ('m1lin', 'a1'), ('m1cal', 'bcal'), ('b', 'a1')] if MODE == 'primary' else [])
for a, b in CONTRASTS: S[f'dAUROC_{a}_vs_{b}'], S[f'dBSS_{a}_vs_{b}'] = contrast(S, a, b)
S.to_csv(f'{OUT}/per_cluster_vector_scores_{MODE}.csv', index=False)
res = {}
if MODE == 'primary':
    P = S[S.role == 'primary']
    DRUGS = ['gentamicin', 'tobramycin', 'amikacin']
    def cluster_level(P, col, clusters, rule='complete'):
        out = {}
        for g in clusters:
            x = P[P.cluster == g]; dm = []
            for d in DRUGS:
                xd = x[(x.drug == d) & x.eligible] if rule == 'partial' else x[x.drug == d]
                if len(xd): dm.append(xd[col].mean())
            out[int(g)] = float(np.mean(dm)) if dm else np.nan
        return out
    prim = ES['primary_set']; G = len(prim)
    def desc(vals):
        v = np.array([x for x in vals.values() if not np.isnan(x)])
        return dict(n_clusters=int(len(v)), mean=float(v.mean()), sd=float(v.std(ddof=1)) if len(v) > 1 else None, min=float(v.min()), max=float(v.max()),
                    genome_weighted_mean=float(np.average(v, weights=[SIZES[g] for g, x in vals.items() if not np.isnan(x)])))
    pc = {}
    for a, b in CONTRASTS:
        for m in ['dAUROC', 'dBSS']: pc[f'{m}_{a}_vs_{b}'] = cluster_level(P, f'{m}_{a}_vs_{b}', prim)
    PC = pd.DataFrame(pc); PC.index.name = 'cluster'; PC.insert(0, 'n_genomes', [int(SIZES[g]) for g in PC.index]); PC.to_csv(f'{OUT}/per_cluster_scores_primary_set.csv')
    res['G_prime'] = G; res['primary_set'] = prim
    res['formal_test'] = 'NOT PERFORMED: G\' = %d < 6 (plan §3 floor, §8 S2). Claims A and B are not made. No p-value, CI or Holm step computed.' % G
    res['primary_endpoints_descriptive'] = {k: dict(per_cluster=pc[k], **desc(pc[k])) for k in ['dAUROC_m1_vs_a1', 'dBSS_m1_vs_a1', 'dBSS_m1_vs_b']}
    res['margin_reference'] = dict(A1_margin=-0.02, A2_margin=-0.03, B_margin=0.0,
                                   clusters_with_dAUROC_m1_a1_below_minus_0p02=[g for g, v in pc['dAUROC_m1_vs_a1'].items() if v <= -0.02],
                                   clusters_with_dBSS_m1_a1_below_minus_0p03=[g for g, v in pc['dBSS_m1_vs_a1'].items() if v <= -0.03],
                                   clusters_with_dBSS_m1_b_le_0=[g for g, v in pc['dBSS_m1_vs_b'].items() if v <= 0])
    res['secondary_descriptive'] = {k: dict(per_cluster=v, **desc(v)) for k, v in pc.items() if k not in res['primary_endpoints_descriptive']}
    # exploratory sets (descriptive only)
    anyel = sorted(P[P.eligible].cluster.unique().tolist())
    res['exploratory_partial_drug_set'] = {k: dict(per_cluster=cluster_level(P, k, anyel, 'partial'), **desc(cluster_level(P, k, anyel, 'partial'))) for k in ['dAUROC_m1_vs_a1', 'dBSS_m1_vs_a1', 'dBSS_m1_vs_b']}
    dl = {}
    for d in DRUGS:
        cl = P[P.drug == d].groupby('cluster').eligible.all(); cl = sorted(cl[cl].index.tolist())
        dl[d] = {k: dict(per_cluster={int(g): float(P[(P.drug == d) & (P.cluster == g)][k].mean()) for g in cl}) for k in ['dAUROC_m1_vs_a1', 'dBSS_m1_vs_a1', 'dBSS_m1_vs_b']}
        for k in dl[d]: dl[d][k].update(desc(dl[d][k]['per_cluster']))
    res['exploratory_drug_level_set'] = dl
    without15 = [g for g in prim if g != 15]
    res['leave_out_cluster15_descriptive'] = {k: desc({g: pc[k][g] for g in without15}) for k in ['dAUROC_m1_vs_a1', 'dBSS_m1_vs_a1', 'dBSS_m1_vs_b']}
    # corrected-t factor c (reported only; not used)
    L = pd.read_csv(f'{OUT}/data/mic_intervals_eval2259.csv', dtype={'genome_id': str}).merge(pd.read_csv(f'{OUT}/data/clusters.csv', dtype={'genome_id': str}), on='genome_id')
    rho = {g: float(np.mean([(L[(L.drug == d) & (L.cluster == g)].shape[0]) / (L[L.drug == d].shape[0] - L[(L.drug == d) & (L.cluster == g)].shape[0]) for d in DRUGS])) for g in prim}
    res['corrected_t_factor_c_not_used'] = 1 + sum(rho.values())
# pooled OOF over all 9 clusters (exploratory, different estimand), per vector
pooled = {}
for (d, t), s in V.groupby(['drug', 't']):
    s = s[s.y.notna()]; y = s.y.values; ref = np.array([BSR[f'{d}|{t}|{g}']['bs_ref'] for g in s.cluster])
    q = dict(n=len(s), pos=int(y.sum()))
    for a in ARMS:
        p = s[f'p_{a}'].values; q[f'AUC_{a}'] = float(roc_auc_score(y, p)); q[f'BS_{a}'] = brier(p, y); q[f'BSS_{a}'] = 1 - q[f'BS_{a}'] / float(ref.mean())   # pooled AUROC on p for every arm (D4)
    # delete-one-cluster jackknife SE of the M1-a1 and M1-b differences
    for a, b in [('m1', 'a1'), ('m1', 'b')]:
        th = []
        for g in sorted(s.cluster.unique()):
            u = s[s.cluster != g]; yu = u.y.values
            if 0 < yu.sum() < len(yu):
                th.append((roc_auc_score(yu, u[f'p_{a}']) - roc_auc_score(yu, u[f'p_{b}']), brier(u[f'p_{b}'].values, yu) - brier(u[f'p_{a}'].values, yu)))
        th = np.array(th); G9 = len(th); se = np.sqrt((G9 - 1) / G9 * ((th - th.mean(0)) ** 2).sum(0))
        q[f'dAUC_{a}_vs_{b}'] = q[f'AUC_{a}'] - q[f'AUC_{b}']; q[f'dBS_{b}_minus_{a}'] = q[f'BS_{b}'] - q[f'BS_{a}']; q[f'jk_se_dAUC_{a}_vs_{b}'] = float(se[0]); q[f'jk_se_dBS_{a}_vs_{b}'] = float(se[1])
    pooled[f'{d}_{t}'] = q
res['pooled_oof_all_clusters_exploratory'] = pooled
# descriptive flag per drug (pooled a1)
res['NI_uninformative_flag'] = {k: bool(v['AUC_a1'] < 0.60 or v['BSS_a1'] <= 0) for k, v in pooled.items()}
# calibration slope per arm pooled over the vectors in this mode (all clusters)
def calib(p, y):
    z = np.log(np.clip(p, 1e-6, 1 - 1e-6) / (1 - np.clip(p, 1e-6, 1 - 1e-6))); A = np.c_[np.ones_like(z), z]; th = np.zeros(2)
    for _ in range(100):
        qq = 1 / (1 + np.exp(-A @ th)); W = qq * (1 - qq); th = th + np.linalg.solve(A.T @ (A * W[:, None]), A.T @ (y - qq))
    return dict(intercept=float(th[0]), slope=float(th[1]))
D5 = V[V.y.notna()]
res['calibration_slope_pooled'] = {a: calib(D5[f'p_{a}'].values, D5.y.values) for a in ['m1', 'a1', 'b'] + (['m1cal', 'm1lin', 'bstated'] if MODE == 'primary' else [])}
# M1 held-out interval log-likelihood vs intercept-only null (per drug, pooled over clusters)
O = pd.read_csv(f'{R}/heldout_drug_level.csv', dtype={'genome_id': str})
L = pd.read_csv(f'{OUT}/data/mic_intervals_eval2259.csv', dtype={'genome_id': str}).merge(pd.read_csv(f'{OUT}/data/clusters.csv', dtype={'genome_id': str}), on='genome_id')
ll = {}
for d, od in O.groupby('drug'):
    m1 = []; nl = []; lin = []
    for g, o in od.groupby('cluster'):
        tr = L[(L.drug == d) & (L.cluster != g)]; lo, hi = tr.lo.values, tr.hi.values; fam = o.family.iloc[0]
        r0 = minimize(lambda p: nll_gh(np.full(len(lo), p[0]), lo, hi, math.exp(p[1]), fam)[0].sum(), [np.median(np.r_[lo[np.isfinite(lo)], hi[np.isfinite(hi)]]), 0.0], method='Nelder-Mead', options=dict(xatol=1e-8, fatol=1e-10, maxiter=5000))
        m1 += list(-nll_gh(o['T'].values, o.lo.values, o.hi.values, o.sigma.iloc[0], fam)[0]); nl += list(-nll_gh(np.full(len(o), r0.x[0]), o.lo.values, o.hi.values, math.exp(r0.x[1]), fam)[0])
        if 'T_lin' in o: lin += list(-nll_gh(o['T_lin'].values, o.lo.values, o.hi.values, o.sigma.iloc[0], fam)[0])
    ll[d] = dict(n=len(m1), M1=float(np.mean(m1)), null=float(np.mean(nl)), M1_minus_null=float(np.mean(m1) - np.mean(nl)), **({'M1lin': float(np.mean(lin))} if lin else {}))
res['interval_loglik_nats_per_genome'] = ll
json.dump(res, open(f'{OUT}/loco_results_{MODE}.json', 'w'), indent=1, default=lambda o: int(o) if isinstance(o, np.integer) else float(o))
print(json.dumps({k: v for k, v in res.items() if k not in ('pooled_oof_all_clusters_exploratory',)}, indent=1, default=float)[:12000])
