# v7 LOCO data prep. Reads: cluster list (genome_id, fastbaps); §7 vocabulary (column names of X_dev777, no dev rows used);
# AMRFinderPlus TSVs of the 2,259; Kp MIC metadata restricted to the 2,259 (no SIR / phenotype / criterion / ST columns). No clade_k, T', sealed labels.
import os, sys, json, math, hashlib
import numpy as np, pandas as pd
BASE = '/workspace/lineageguard/al_redesign'; sys.path.insert(0, BASE + '/lgal'); os.chdir(BASE)
from lgal.amrfinder_parse import parse_kept_rows, feature_units_from_rows
OUT = 'v7/loco/data'; os.makedirs(OUT, exist_ok=True)
assert hashlib.sha256(open('v7/cluster_list_fastbaps_2259.tsv', 'rb').read()).hexdigest() == '893a239b9b8cb659f811899f87298aee10ca9f218644df6694cb76f760b2ccf1'
cl = pd.read_csv('v7/cluster_list_fastbaps_2259.tsv', sep='\t', dtype=str); cl['cluster'] = cl.fastbaps.astype(float).astype(int)
assert len(cl) == 2259 and cl.genome_id.is_unique
assert sorted(cl.cluster.value_counts().tolist(), reverse=True) == [610, 576, 425, 217, 112, 96, 77, 77, 69]
vocab = list(pd.read_csv('v7/dev_sanity/data/X_dev777.csv.gz', index_col=0, nrows=0).columns)   # header only
assert len(vocab) == 398
evU = {g: feature_units_from_rows(parse_kept_rows(f'pilot_v51/amrfinder/tsv/kp_{g}.tsv')) for g in cl.genome_id}
evunion = set().union(*evU.values()); assert evunion <= set(vocab)
ids = list(cl.genome_id); X = np.zeros((len(ids), len(vocab)), np.int8); col = {u: j for j, u in enumerate(vocab)}
for i, g in enumerate(ids):
    for u in evU[g]: X[i, col[u]] = 1
pd.DataFrame(X, index=ids, columns=vocab).to_csv(f'{OUT}/X_eval2259.csv.gz')
cl[['genome_id', 'cluster']].to_csv(f'{OUT}/clusters.csv', index=False)
counts = dict(n_genomes=len(ids), n_vocab_union=len(vocab), n_vocab_in_eval=len(evunion), n_vocab_nonconstant_eval=int(((X.sum(0) > 0) & (X.sum(0) < len(X))).sum()),
              n_eval_zero_units=int((X.sum(1) == 0).sum()), median_units=float(np.median(X.sum(1))), cluster_sizes=cl.cluster.value_counts().to_dict())
dev = set(pd.read_csv('v7/dev_sanity/data/st_dev777.csv', dtype=str).genome_id); assert not (dev & set(ids)); counts['dev777_overlap'] = 0
cols = ['genome_id', 'antibiotic', 'measurement_sign', 'measurement_value', 'measurement_unit', 'laboratory_typing_method']
keep = set(ids); parts = []
for ch in pd.read_csv('data/AMR_prediction/metadata/metadata_Klebsiella_pneumoniae_checkm.tsv', sep='\t', dtype=str, usecols=cols, chunksize=20000):
    parts.append(ch[ch.genome_id.isin(keep)])
m = pd.concat(parts); assert set(m.genome_id) <= keep
INF = math.inf
def k_of(v):
    l = math.log2(v); r = round(l)
    return (r, False) if abs(l - r) < 0.1 else (math.ceil(l), True)
def interval(sign, val):
    v = float(str(val).split('/')[0]); k, off = k_of(v)
    sign = sign if isinstance(sign, str) and sign.strip() else '='
    if sign in ('=', '=='): return (k - 1, k), off, 'exact', k
    if sign == '<=': return (-INF, k), off, 'left', k
    if sign == '<': return (-INF, k - 1), off, 'left', k
    if sign == '>': return (k, INF), off, 'right', k
    if sign == '>=': return (k - 1, INF), off, 'right', k
    raise ValueError(sign)
DRUGS = ['gentamicin', 'tobramycin', 'amikacin', 'piperacillin_tazobactam', 'meropenem', 'imipenem', 'cefepime']
lab = []; ds = {}
for drug in DRUGS:
    x = m[(m.antibiotic == drug) & (m.measurement_unit == 'mg/L') & m.measurement_value.notna()]
    nd = int(x.laboratory_typing_method.fillna('').str.contains('disk', case=False).sum())
    x = x[~x.laboratory_typing_method.fillna('').str.contains('disk', case=False)]
    rows = []
    for gid, sg, v in zip(x.genome_id, x.measurement_sign, x.measurement_value):
        iv, off, kind, k = interval(sg, v); rows.append((gid, iv[0], iv[1], off, kind, k))
    df = pd.DataFrame(rows, columns=['genome_id', 'lo', 'hi', 'offgrid', 'kind', 'k_stated'])
    nun = df.groupby('genome_id').apply(lambda s: s[['lo', 'hi']].drop_duplicates().shape[0])
    conf = set(nun[nun > 1].index)
    df = df[~df.genome_id.isin(conf)].drop_duplicates('genome_id').copy(); df['drug'] = drug
    lab.append(df)
    ds[drug] = dict(n=int(len(df)), n_conflict_dropped=len(conf), n_disk_rows_dropped=nd, n_offgrid_rounded=int(df.offgrid.sum()), kind=df.kind.value_counts().to_dict())
L = pd.concat(lab); L.to_csv(f'{OUT}/mic_intervals_eval2259.csv', index=False)
json.dump(dict(counts=counts, drugs=ds), open(f'{OUT}/prep_summary.json', 'w'), indent=1, default=str)
print(json.dumps(dict(counts=counts, drugs=ds), indent=1, default=str))
