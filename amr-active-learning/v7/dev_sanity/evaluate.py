# Gate metrics from out-of-fold dev predictions (run_dev_sanity.py). Dev genomes only.
import json, math, os, numpy as np, pandas as pd
from sklearn.metrics import roc_auc_score
import sys; sys.path.insert(0, '/workspace/lineageguard/al_redesign/v7/dev_sanity'); from run_dev_sanity import calib, VECTORS, DRUGS
os.chdir('/workspace/lineageguard/al_redesign/v7/dev_sanity/results')
O = pd.read_csv('oof_drug_level.csv', dtype={'genome_id': str}); V = pd.read_csv('oof_vector_level.csv', dtype={'genome_id': str})
sel = json.load(open('selection.json'))
out = {'ii': {}, 'iii': {}, 'iv': {}, 'b_descriptive': {}, 'selection': sel}
for d in DRUGS:
    s = O[O.drug == d]; diff = s.ll_m1 - s.ll_null
    pf = s.groupby('fold').apply(lambda x: float((x.ll_m1 - x.ll_null).mean())).to_dict()
    out['ii'][d] = dict(n=int(len(s)), ll_m1_mean=float(s.ll_m1.mean()), ll_null_mean=float(s.ll_null.mean()), diff_nats_per_genome=float(diff.mean()),
                        diff_se=float(diff.std(ddof=1) / math.sqrt(len(s))), diff_vs_null_fixed_sigma=float((s.ll_m1 - s.ll_null_fixsig).mean()),
                        per_fold_diff=pf, beats_null=bool(diff.mean() > 0),
                        mean_T_seed_sd=float(s.T_seed_sd.mean()))
nbeat = sum(v['beats_null'] for v in out['ii'].values()); out['ii_pass'] = nbeat >= 2; out['ii_n_drugs_beating_null'] = nbeat
D = V[V.y.notna()].copy()
out['iii'] = dict(pooled=calib(D.p_m1.values, D.y.values), per_vector={})
for d, t in VECTORS:
    s = D[(D.drug == d) & (D.t == t)]
    out['iii']['per_vector'][f'{d}_{t}'] = calib(s.p_m1.values, s.y.values) if s.y.nunique() == 2 else 'no decidable variation'
sl = out['iii']['pooled']['slope']; out['iii_pass'] = bool(0.7 <= sl <= 1.3)
for d, t in VECTORS:
    a = V[(V.drug == d) & (V.t == t)]; s = a[a.y.notna()]; y = s.y.values
    br = lambda p: float(np.mean((p - y) ** 2))
    out['iv'][f'{d}_{t}'] = dict(n_mic=int(len(a)), n_decidable=int(len(s)), n_undecidable=int(a.y.isna().sum()), n_pos=int(y.sum()), prevalence=float(y.mean()),
        auroc_M1_on_T=float(roc_auc_score(y, s['T'])), auroc_a1=float(roc_auc_score(y, s.m_a1)),
        brier_M1=br(s.p_m1.values), brier_a1=br(s.p_a1.values), brier_const_prev=float(y.mean() * (1 - y.mean())))
    out['b_descriptive'][f'{d}_{t}'] = dict(auroc_b=float(roc_auc_score(y, s.yhat_b)), brier_b=br(s.p_b.values),
        cal_slope_b=calib(s.p_b.values, y)['slope'])
for arm in ['M1', 'a1']:
    out['iv'][f'mean_over_5_auroc_{arm}'] = float(np.mean([out['iv'][f'{d}_{t}'][f'auroc_{arm}' if arm == 'a1' else 'auroc_M1_on_T'] for d, t in VECTORS]))
    out['iv'][f'mean_over_5_brier_{arm}'] = float(np.mean([out['iv'][f'{d}_{t}'][f'brier_{arm}'] for d, t in VECTORS]))
out['iii_pooled_a1'] = calib(D.p_a1.values, D.y.values)
json.dump(out, open('gate_metrics.json', 'w'), indent=1)
print(json.dumps({k: v for k, v in out.items() if k != 'selection'}, indent=1))
for arm in sel: print(arm, sel[arm])
