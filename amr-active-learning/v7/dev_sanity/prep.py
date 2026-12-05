# v7 §7 dev-only data prep. Reads: Yu split column only (genome_id, split); AMRFinderPlus TSVs (dev 777 + eval 2259, features only);
# Kp MIC metadata restricted to the 777 dev genomes. Never reads clade_k, SIR, T' or sealed labels.
import os, sys, glob, json, math
import numpy as np, pandas as pd
BASE = '/workspace/lineageguard/al_redesign'
sys.path.insert(0, BASE + '/lgal')
from lgal.amrfinder_parse import parse_kept_rows, feature_units_from_rows
os.chdir(BASE)
OUT = 'v7/dev_sanity/data'; os.makedirs(OUT, exist_ok=True)
d = 'data/AMR_prediction/clade_split/Klebsiella_pneumoniae'
S = pd.concat([pd.read_csv(f, sep='\t', dtype=str, usecols=['genome_id', 'split']) for f in sorted(glob.glob(d + '/train_test_split_*.tsv'))])
g = S.groupby('genome_id').split.agg(set)
dev = set(g[g.apply(lambda s: s <= {'training', 'val'})].index); assert len(dev) == 856
ids = [l.strip() for l in open('v7/dev856_annot/dev856_bvbrc_ids.txt') if l.strip()]
tsvdir = 'v7/dev856_annot/tsv'
annot = {f[3:-4] for f in os.listdir(tsvdir) if f.startswith('kp_') and f.endswith('.tsv')}
assert len(ids) == 802 and set(ids) == annot
use = sorted(annot & dev); mism = sorted(annot - dev); unann = sorted(dev - annot)
cl = pd.read_csv('v7/cluster_list_fastbaps_2259.tsv', sep='\t', dtype=str)  # genome_id only used (fastbaps column not used)
evalids = sorted(cl.genome_id)
assert len(evalids) == 2259 and not (set(use) & set(evalids))
assert not (set(mism) & set(S.genome_id)) and not (set(mism) & set(evalids))
counts = dict(n_files=len(annot), n_dev856=len(dev), n_exact_dev=len(use), n_mismatched_excluded=len(mism), n_dev_unannotated=len(unann))
assert (counts['n_exact_dev'], counts['n_mismatched_excluded'], counts['n_dev_unannotated']) == (777, 25, 79)
# features (label-free); vocabulary = union over 777 dev + 2259 eval
def units(path): return feature_units_from_rows(parse_kept_rows(path))
devU = {gid: units(f'{tsvdir}/kp_{gid}.tsv') for gid in use}
evU = {gid: units(f'pilot_v51/amrfinder/tsv/kp_{gid}.tsv') for gid in evalids}
vocab = sorted(set().union(*devU.values()) | set().union(*evU.values()))
X = pd.DataFrame(0, index=use, columns=vocab, dtype=np.int8)
for gid, u in devU.items(): X.loc[gid, sorted(u)] = 1
X.to_parquet(f'{OUT}/X_dev777.parquet') if False else X.to_csv(f'{OUT}/X_dev777.csv.gz')
counts.update(n_vocab=len(vocab), n_vocab_in_dev=int((X.sum(0) > 0).sum()), n_vocab_dev_nonconstant=int(((X.sum(0) > 0) & (X.sum(0) < len(X))).sum()),
              n_vocab_eval_only=len(set().union(*evU.values()) - set().union(*devU.values())), n_dev_zero_units=int((X.sum(1) == 0).sum()),
              median_units_per_dev_genome=float(X.sum(1).median()))
# metadata: restricted to the 777 immediately (chunked), only needed columns (no SIR / phenotype columns)
cols = ['genome_id', 'antibiotic', 'measurement_sign', 'measurement_value', 'measurement_unit', 'laboratory_typing_method', 'ST']
keep = set(use); parts = []
for ch in pd.read_csv('data/AMR_prediction/metadata/metadata_Klebsiella_pneumoniae_checkm.tsv', sep='\t', dtype=str, usecols=cols, chunksize=20000):
    parts.append(ch[ch.genome_id.isin(keep)])
m = pd.concat(parts); assert set(m.genome_id) <= keep
st = m.groupby('genome_id').ST.agg(lambda s: sorted(set(s.dropna())))
assert st.map(len).max() <= 1
stg = pd.Series({gid: (f'ST{int(float(st[gid][0]))}' if gid in st.index and st[gid] else 'ST_missing') for gid in use})
counts['n_st_groups'] = int(stg.nunique()); counts['st_missing_genomes'] = sorted(stg[stg == 'ST_missing'].index); counts['n_ST0'] = int((stg == 'ST0').sum())
stg.rename('st').to_csv(f'{OUT}/st_dev777.csv', index_label='genome_id')
INF = math.inf
def k_of(v):
    l = math.log2(v); r = round(l)
    return (r, False) if abs(l - r) < 0.1 else (math.ceil(l), True)   # off-grid -> round up (flagged)
def interval(sign, val):
    """Plan §2: reported k -> (k-1, k]; <=k -> (-inf,k]; <k -> (-inf,k-1]; >k -> (k,inf); >=k -> (k-1,inf)."""
    v = float(str(val).split('/')[0]); k, off = k_of(v)
    sign = sign if isinstance(sign, str) and sign.strip() else '='
    if sign in ('=', '=='): return (k - 1, k), off, 'exact'
    if sign == '<=': return (-INF, k), off, 'left'
    if sign == '<': return (-INF, k - 1), off, 'left'
    if sign == '>': return (k, INF), off, 'right'
    if sign == '>=': return (k - 1, INF), off, 'right'
    raise ValueError(sign)
lab = []; drugstats = {}
for drug in ['gentamicin', 'tobramycin', 'amikacin']:
    x = m[(m.antibiotic == drug) & (m.measurement_unit == 'mg/L') & m.measurement_value.notna()]
    nd = int(x.laboratory_typing_method.fillna('').str.contains('disk', case=False).sum())
    x = x[~x.laboratory_typing_method.fillna('').str.contains('disk', case=False)]
    rows = []
    for gid, sg, v in zip(x.genome_id, x.measurement_sign, x.measurement_value):
        iv, off, kind = interval(sg, v); rows.append((gid, iv[0], iv[1], off, kind))
    df = pd.DataFrame(rows, columns=['genome_id', 'lo', 'hi', 'offgrid', 'kind'])
    nun = df.groupby('genome_id').apply(lambda s: s[['lo', 'hi']].drop_duplicates().shape[0])
    conf = set(nun[nun > 1].index)
    df = df[~df.genome_id.isin(conf)].drop_duplicates('genome_id').copy(); df['drug'] = drug
    lab.append(df)
    drugstats[drug] = dict(n=int(len(df)), n_conflict_dropped=len(conf), n_disk_rows_dropped=nd, n_offgrid_rounded=int(df.offgrid.sum()),
                           kind=df.kind.value_counts().to_dict(),
                           left_bounds_mgL={str(2.0 ** b): int(c) for b, c in df[df.kind == 'left'].hi.value_counts().sort_index().items()},
                           right_lo_log2={str(b): int(c) for b, c in df[df.kind == 'right'].lo.value_counts().sort_index().items()})
L = pd.concat(lab); L.to_csv(f'{OUT}/mic_intervals_dev777.csv', index=False)
json.dump(dict(counts=counts, drugs=drugstats), open(f'{OUT}/prep_summary.json', 'w'), indent=1, default=str)
print(json.dumps(dict(counts=counts, drugs=drugstats), indent=1, default=str))
