# Step 3: POST-HOC EXPLORATORY diagnostic, outside v7 claims. Murphy (1973) Brier decomposition, binned reliability, oracle recalibration (uses held-out labels: diagnostic only, never a model),
# and predicted vs empirical MIC distribution. Reads saved held-out predictions only.
import json, numpy as np, pandas as pd
from scipy.optimize import minimize
from scipy.stats import norm, logistic
B = '/workspace/lineageguard/al_redesign/v7/loco'
V = pd.read_csv(f'{B}/results_primary/heldout_vector_level.csv', dtype={'genome_id': str})
BSR = json.load(open(f'{B}/results_primary/bs_ref.json'))
LAB = pd.read_csv(f'{B}/data/mic_intervals_eval2259.csv', dtype={'genome_id': str}).merge(pd.read_csv(f'{B}/data/clusters.csv', dtype={'genome_id': str}), on='genome_id')
EDGES = np.linspace(0, 1, 11)
def murphy(p, y):
    N = len(y); ob = y.mean(); k = np.clip(np.digitize(p, EDGES[1:-1]), 0, 9); REL = RES = 0.0; bins = []
    for b in range(10):
        m = k == b
        if m.any():
            nk = m.sum(); pk = p[m].mean(); ok = y[m].mean(); REL += nk / N * (pk - ok) ** 2; RES += nk / N * (ok - ob) ** 2
            bins.append(dict(bin=b, n=int(nk), mean_p=float(pk), obs=float(ok)))
    BS = float(np.mean((p - y) ** 2)); UNC = ob * (1 - ob)
    return dict(BS=BS, REL=float(REL), RES=float(RES), UNC=float(UNC), within_bin_residual=float(BS - (REL - RES + UNC)), mean_p=float(p.mean()), obs=float(ob), cal_in_large=float(p.mean() - ob)), bins
def lg(p): p = np.clip(p, 1e-6, 1 - 1e-6); return np.log(p / (1 - p))
def recal(p, y):   # oracle logistic recalibration on held-out labels (diagnostic only)
    z = lg(p); sig = lambda u: 1 / (1 + np.exp(-u))
    nll = lambda th, slope_free: -np.sum(y * np.log(sig(th[0] + (th[1] if slope_free else 1) * z) + 1e-12) + (1 - y) * np.log(1 - sig(th[0] + (th[1] if slope_free else 1) * z) + 1e-12))
    a = minimize(lambda th: nll([th[0], 1], False), [0.0], method='BFGS').x[0]
    ab = minimize(lambda th: nll(th, True), [0.0, 1.0], method='BFGS').x
    return dict(intercept_shift_only=float(a), BS_after_intercept_only=float(np.mean((sig(a + z) - y) ** 2)),
                cal_intercept=float(ab[0]), cal_slope=float(ab[1]), BS_after_intercept_slope=float(np.mean((sig(ab[0] + ab[1] * z) - y) ** 2)))
rows = []; binrows = []
def run(label, s):
    y = s.y.values
    for a in ['m1', 'a1', 'b']:
        p = s[f'p_{a}'].values; mu, bins = murphy(p, y); rc = recal(p, y)
        rows.append(dict(set=label, arm=a, n=len(y), **mu, **rc)); binrows.extend(dict(set=label, arm=a, **b) for b in bins)
T = V[(V.drug == 'tobramycin') & V.y.notna()]
TOB_CL = [8, 10, 11, 12, 13, 14, 15]   # tobramycin-eligible clusters (eligibility_table.csv)
for t in [4, 8]:
    run(f'tobramycin t={t} pooled eligible clusters', T[(T.t == t) & T.cluster.isin(TOB_CL)])
    for g in TOB_CL: run(f'tobramycin t={t} cluster {g}', T[(T.t == t) & (T.cluster == g)])
A12 = V[(V.drug == 'amikacin') & (V.t == 16) & (V.cluster == 12) & V.y.notna()]; run('amikacin t=16 cluster 12', A12)
R = pd.DataFrame(rows); R.to_csv('murphy_decomposition.csv', index=False); pd.DataFrame(binrows).to_csv('reliability_bins.csv', index=False)
# predicted vs empirical MIC distribution: P(reported >= 2^k) for M1 (from T, sigma, family) vs empirical share among rows decidable at that cut
def sf(z, fam): return norm.sf(z) if fam == 'normal' else logistic.sf(z)
dist = []
for d, gs in [('tobramycin', TOB_CL), ('amikacin', [12])]:
    H = V[(V.drug == d)].drop_duplicates(['genome_id'])
    for g in gs:
        h = H[H.cluster == g]; L = LAB[(LAB.drug == d) & (LAB.cluster == g)]; Ltr = LAB[(LAB.drug == d) & (LAB.cluster != g)]
        for k in range(-1, 8):
            c = k - 1; pm = float(np.mean(sf((c - h['T'].values) / h.sigma.values, h.family.iloc[0])))
            pb = float(np.mean(1 - (norm.cdf((k - 0.5 - h.yhat_b.values) / h.s_b.values) if h.family.iloc[0] == 'normal' else logistic.cdf((k - 0.5 - h.yhat_b.values) / h.s_b.values))))
            def emp(LL):
                dec = (LL.lo >= c) | (LL.hi <= c); return float((LL.lo[dec] >= c).mean()) if dec.sum() else np.nan, int(dec.sum())
            e, nd = emp(L); etr, ndtr = emp(Ltr)
            dist.append(dict(drug=d, cluster=g, cut_mgL=2.0 ** k, M1_mean_pred=pm, b_mean_pred=pb, heldout_emp=e, heldout_n_dec=nd, train_emp=etr, train_n_dec=ndtr,
                             M1_family=h.family.iloc[0], M1_sigma=float(h.sigma.iloc[0])))
pd.DataFrame(dist).to_csv('predicted_vs_empirical_mic_cdf.csv', index=False)
# reported-value tables (for any bimodality statement)
tabs = {}
for d, gs in [('tobramycin', TOB_CL), ('amikacin', [12])]:
    x = LAB[LAB.drug == d].copy(); x['rep'] = np.where(x.kind == 'exact', '=', np.where(x.kind == 'left', '<=', '>')) + (2.0 ** x.k_stated).map(lambda v: f'{v:g}')
    for g in gs: tabs[f'{d}|{g}'] = x[x.cluster == g].rep.value_counts().to_dict()
    tabs[f'{d}|all'] = x.rep.value_counts().to_dict()
json.dump(tabs, open('reported_mic_value_tables.json', 'w'), indent=1)
pd.set_option('display.width', 250); pd.set_option('display.max_columns', 30)
print(R[R.set.str.contains('pooled') | R.set.str.contains('amikacin')].round(4).to_string())
print(pd.DataFrame(dist)[lambda x: x.cluster == 12].round(3).to_string())
print(tabs['amikacin|12']); print(tabs['tobramycin|all'])
