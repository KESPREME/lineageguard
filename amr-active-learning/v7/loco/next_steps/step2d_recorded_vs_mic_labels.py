# Step 2d (part of the reference (c) audit, descriptive): recorded SIR (R/S, the (c) training label) vs MIC-derived labels at current and old-CLSI thresholds.
import math, json, numpy as np, pandas as pd
BASE = '/workspace/lineageguard/al_redesign'; B = f'{BASE}/v7/loco'
LAB = pd.read_csv(f'{B}/data/mic_intervals_eval2259.csv', dtype={'genome_id': str})
out = []
for d, ts in [('gentamicin', [4, 8, 16]), ('tobramycin', [4, 8, 16]), ('amikacin', [16, 64])]:
    s = pd.read_csv(f'{BASE}/data/mendeley_kp/train_test_split_{d}.tsv', sep='\t', dtype=str, usecols=['genome_id', 'SIR']).dropna(subset=['genome_id'])
    s = s[s.genome_id.isin(set(LAB.genome_id)) & s.SIR.isin(['R', 'S'])].drop_duplicates(); s = s[~s.genome_id.duplicated(keep=False)]
    x = LAB[LAB.drug == d].merge(s, on='genome_id')
    for t in ts:
        c = math.log2(t) - 1; y = np.where(x.lo >= c, 1.0, np.where(x.hi <= c, 0.0, np.nan)); m = ~np.isnan(y); r = (x.SIR == 'R').values
        out.append(dict(drug=d, t=t, n_both=int(m.sum()), agree=float(np.mean(r[m] == (y[m] == 1))), recR_micneg=int((r[m] & (y[m] == 0)).sum()), recS_micpos=int((~r[m] & (y[m] == 1)).sum()),
                        recorded_R_share=float(r[m].mean()), mic_pos_share=float(y[m].mean())))
O = pd.DataFrame(out); O.to_csv('recorded_SIR_vs_MIC_label_agreement.csv', index=False); print(O.round(3).to_string())
