# Eligibility (§3): >= 10 positive and >= 10 negative decidable held-out rows per (cluster, vector). Written before any model is fitted.
import os, json, math, time
import numpy as np, pandas as pd
os.chdir('/workspace/lineageguard/al_redesign'); D = 'v7/loco/data'; OUT = 'v7/loco'
C = pd.read_csv(f'{D}/clusters.csv', dtype={'genome_id': str}); L = pd.read_csv(f'{D}/mic_intervals_eval2259.csv', dtype={'genome_id': str})
L = L.merge(C, on='genome_id')
PRIMARY = [('gentamicin', 4), ('gentamicin', 8), ('tobramycin', 4), ('tobramycin', 8), ('amikacin', 16)]
DESCR = [('piperacillin_tazobactam', 16), ('piperacillin_tazobactam', 32), ('meropenem', 4), ('imipenem', 4), ('cefepime', 16),
         ('gentamicin', 16), ('tobramycin', 16), ('amikacin', 64), ('amikacin', 8)]
def dec(lo, hi, t):
    c = math.log2(t) - 1; y = np.full(len(lo), np.nan); y[lo >= c] = 1; y[hi <= c] = 0; return y
sizes = C.cluster.value_counts()
rows = []
for role, VV in [('primary', PRIMARY), ('descriptive', DESCR)]:
    for d, t in VV:
        x = L[L.drug == d].copy(); x['y'] = dec(x.lo.values, x.hi.values, t)
        for g in sorted(sizes.index):
            s = x[x.cluster == g]; pos = int((s.y == 1).sum()); neg = int((s.y == 0).sum()); und = int(s.y.isna().sum())
            reason = []
            if pos < 10: reason.append(f'positives {pos} < 10')
            if neg < 10: reason.append(f'negatives {neg} < 10')
            rows.append(dict(role=role, drug=d, t=t, cluster=g, n_genomes=int(sizes[g]), n_mic=len(s), no_mic=int(sizes[g] - len(s)), decidable=pos + neg,
                             undecidable=und, pos=pos, neg=neg, eligible=not reason, reason='; '.join(reason)))
E = pd.DataFrame(rows); E.to_csv(f'{OUT}/eligibility_table.csv', index=False)
P = E[E.role == 'primary']
allv = P.groupby('cluster').eligible.all(); prim = sorted(allv[allv].index.tolist())
summ = dict(written=time.strftime('%Y-%m-%d %H:%M:%S IST'), primary_set=prim, G_prime=len(prim), excluded={int(g): P[(P.cluster == g) & ~P.eligible][['drug', 't', 'reason']].to_dict('records') for g in allv[~allv].index},
            eligible_per_vector={f'{d}_{t}': int(P[(P.drug == d) & (P.t == t)].eligible.sum()) for d, t in PRIMARY},
            eligible_per_drug_allvectors={d: int(P[P.drug == d].groupby('cluster').eligible.all().sum()) for d in ['gentamicin', 'tobramycin', 'amikacin']},
            formal_test_allowed=len(prim) >= 6)
json.dump(summ, open(f'{OUT}/eligibility_summary.json', 'w'), indent=1, default=int)
print(P.pivot_table(index='cluster', columns=['drug', 't'], values=['pos', 'neg'], aggfunc='first').to_string())
print(json.dumps(summ, indent=1, default=int))
