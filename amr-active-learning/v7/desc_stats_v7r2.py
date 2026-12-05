# v7 round-2 descriptive counts on dev-856 only (Kp genomes that are training/val in EVERY Yu split; never clade_k).
# No model is fitted. Reads MIC strings of dev-856 only. No held-out clade, no sealed label.
import pandas as pd, numpy as np, glob, json, math
rng = np.random.default_rng(20261203)
d = 'data/AMR_prediction/clade_split/Klebsiella_pneumoniae'
S = pd.concat([pd.read_csv(f, sep='\t', dtype=str) for f in glob.glob(d + '/train_test_split_*.tsv')])
g = S.groupby('genome_id').split.agg(set)
dev = set(g[g.apply(lambda s: s <= {'training', 'val'})].index)
assert len(dev) == 856
m = pd.read_csv('data/AMR_prediction/metadata/metadata_Klebsiella_pneumoniae_checkm.tsv', sep='\t', dtype=str)
m = m[m.genome_id.isin(dev)].copy()
assert not (set(m.genome_id) - dev)
# lineage proxy: MLST ST (label-free metadata). dev genomes carry no clade_k label by construction.
st = m.drop_duplicates('genome_id').set_index('genome_id').ST
top = [s for s, c in st.value_counts().items() if c >= 25 and s not in ('0.0',)]
stg = st.map(lambda s: f'ST{int(float(s))}' if s in top else 'other')
INF = math.inf
def k_of(v):
    l = math.log2(v); r = round(l)
    return (r, False) if abs(l - r) < 0.1 else (math.ceil(l), True)  # off-grid -> round up (flagged)
def interval(sign, val):
    v = float(str(val).split('/')[0]); k, off = k_of(v)
    sign = sign if isinstance(sign, str) else '='
    if sign in ('=', '=='): return (k, k), off, 'exact'
    if sign == '<=': return (-INF, k), off, 'left'
    if sign == '<': return (-INF, k - 1), off, 'left'
    if sign == '>': return (k + 1, INF), off, 'right'
    if sign == '>=': return (k, INF), off, 'right'
    raise ValueError(sign)
L = math.log2
# (S_le, R_ge) in mg/L; EUCAST 'R > x' written as R_ge = 2x on the doubling grid.
BP = {
 'gentamicin':  {'clsi_old': (4, 16), 'clsi_cur': (2, 8), 'eucast_v16_1': (2, 4)},
 'tobramycin':  {'clsi_old': (4, 16), 'clsi_cur': (2, 8), 'eucast_v16_1': (2, 4)},
 'amikacin':    {'clsi_old': (16, 64), 'clsi_cur': (4, 16), 'eucast_v16_1': (8, 16)},
 'piperacillin_tazobactam': {'clsi_old': (16, 128), 'clsi_cur': (8, 32), 'eucast_v16_1': (8, 16)},
 # controls: CLSI values from secondary source only (amr-pred CSV citing M100-Ed35); EUCAST v16.1 verified
 'meropenem':   {'clsi_cur': (1, 4), 'eucast_v16_1': (2, 16)},
 'imipenem':    {'clsi_cur': (1, 4), 'eucast_v16_1': (2, 8)},
 'cefepime':    {'clsi_cur': (2, 16), 'eucast_v16_1': (1, 8)},
 'cefoxitin':   {'clsi_cur': (8, 32)},
 'tetracycline':{'clsi_cur': (4, 16)},
}
def cat3(iv, bp):
    lo, hi = iv; s, r = L(bp[0]), L(bp[1])
    if hi <= s: return 'S'
    if lo >= r: return 'R'
    if lo > s and hi < r: return 'I'
    return 'U'  # straddles
def binR(iv, bp):
    lo, hi = iv; r = L(bp[1])
    return 'R' if lo >= r else ('notR' if hi < r else 'U')
def binS(iv, bp):
    lo, hi = iv; s = L(bp[0])
    return 'S' if hi <= s else ('notS' if lo > s else 'U')
def cramers_v(a, b):
    t = pd.crosstab(a, b).values.astype(float)
    if min(t.shape) < 2: return None
    n = t.sum(); e = np.outer(t.sum(1), t.sum(0)) / n
    chi2 = ((t - e) ** 2 / e).sum()
    return float(math.sqrt(chi2 / (n * (min(t.shape) - 1))))
def v_with_perm(a, b, nperm=2000):
    a = pd.Series(list(a)); b = pd.Series(list(b))
    v = cramers_v(a, b)
    if v is None: return None
    null = [cramers_v(a, pd.Series(rng.permutation(b.values))) for _ in range(nperm)]
    return {'V': round(v, 3), 'perm_null_p95': round(float(np.percentile(null, 95)), 3),
            'perm_p': round(float((np.sum(np.array(null) >= v) + 1) / (nperm + 1)), 4), 'n': int(len(a)),
            'levels': [int(a.nunique()), int(b.nunique())]}
out = {'n_dev': len(dev), 'st_groups': stg.value_counts().to_dict(),
       'notes': 'MIC rows: unit mg/L, non-disk methods; off-grid values rounded up to next doubling dilution (flagged); '
                'genomes with >1 conflicting interval dropped. Lineage proxy = MLST ST (dev genomes have no clade_k).',
       'drugs': {}}
for drug, sets in BP.items():
    x = m[(m.antibiotic == drug) & (m.measurement_unit == 'mg/L') & m.measurement_value.notna()]
    x = x[~x.laboratory_typing_method.fillna('').str.contains('disk', case=False)]
    rows = []
    for gid, sg, v, plat, meth in zip(x.genome_id, x.measurement_sign, x.measurement_value,
                                      x.laboratory_typing_platform, x.laboratory_typing_method):
        iv, off, kind = interval(sg, v)
        rows.append((gid, iv, off, kind, plat if isinstance(plat, str) else 'NA', meth if isinstance(meth, str) else 'NA'))
    df = pd.DataFrame(rows, columns=['gid', 'iv', 'off', 'kind', 'plat', 'meth'])
    nconf = df.groupby('gid').iv.nunique().gt(1)
    conflicted = set(nconf[nconf].index)
    df = df[~df.gid.isin(conflicted)].drop_duplicates('gid').reset_index(drop=True)
    df['stg'] = df.gid.map(stg)
    df['plat'] = df.plat.replace({'vitek': 'vitek_2', 'phoenix': 'bd_phoenix'})
    res = {'n_genomes': int(len(df)), 'n_conflicted_dropped': len(conflicted), 'n_offgrid_rounded': int(df.off.sum()),
           'censoring': df.kind.value_counts().to_dict(),
           'left_bounds_mgL': {str(2 ** b): int(c) for b, c in df[df.kind == 'left'].iv.map(lambda t: t[1]).value_counts().sort_index().items()},
           'right_bounds_mgL': {str(2 ** b): int(c) for b, c in df[df.kind == 'right'].iv.map(lambda t: t[0]).value_counts().sort_index().items()},
           'platform': df.plat.value_counts().to_dict(), 'sets': {}}
    for name, bp in sets.items():
        c3 = df.iv.map(lambda t: cat3(t, bp)); bR = df.iv.map(lambda t: binR(t, bp)); bS = df.iv.map(lambda t: binS(t, bp))
        e = {'S_le_R_ge_mgL': list(bp), 'cat3': c3.value_counts().to_dict(), 'R_vs_notR': bR.value_counts().to_dict(),
             'S_vs_notS': bS.value_counts().to_dict(),
             'pct_R_vs_notR_decidable': round(100 * (bR != 'U').mean(), 1),
             'pct_S_vs_notS_decidable': round(100 * (bS != 'U').mean(), 1)}
        per = {}
        for grp, sub in df.assign(bR=bR, bS=bS).groupby('stg'):
            per[grp] = {'n': int(len(sub)), 'R': int((sub.bR == 'R').sum()), 'notR': int((sub.bR == 'notR').sum()),
                        'U_R': int((sub.bR == 'U').sum()), 'U_S': int((sub.bS == 'U').sum())}
        e['per_ST'] = per
        if name == 'clsi_cur':
            e['V_STgroup_x_Sstraddle'] = v_with_perm(df.stg, bS == 'U')
            e['V_platform_x_Sstraddle'] = v_with_perm(df.plat, bS == 'U')
        res['sets'][name] = e
    if 'clsi_old' in sets:
        o = df.iv.map(lambda t: cat3(t, sets['clsi_old'])); n_ = df.iv.map(lambda t: cat3(t, sets['clsi_cur']))
        res['clsi_old_vs_cur'] = pd.crosstab(o, n_).to_dict()
        oR = df.iv.map(lambda t: binR(t, sets['clsi_old'])); nR = df.iv.map(lambda t: binR(t, sets['clsi_cur']))
        both = (oR != 'U') & (nR != 'U')
        res['R_vs_notR_flips_old_to_cur'] = {'n_both_decidable': int(both.sum()), 'n_flip': int((both & (oR != nR)).sum())}
    left = df[df.kind == 'left']
    res['V_STgroup_x_leftbound'] = v_with_perm(left.stg, left.iv.map(lambda t: t[1])) if len(left) > 20 else None
    res['V_STgroup_x_platform'] = v_with_perm(df.stg, df.plat)
    res['V_platform_x_leftbound'] = v_with_perm(left.plat, left.iv.map(lambda t: t[1])) if len(left) > 20 else None
    out['drugs'][drug] = res
json.dump(out, open('v7/desc_stats_v7r2_dev856.json', 'w'), indent=1, default=str)
for drug, r in out['drugs'].items():
    print(drug, 'n', r['n_genomes'], 'conf', r['n_conflicted_dropped'], 'off', r['n_offgrid_rounded'], r['censoring'], 'L', r['left_bounds_mgL'], 'R', r['right_bounds_mgL'])
    for name, e in r['sets'].items():
        print('  ', name, e['S_le_R_ge_mgL'], 'cat3', e['cat3'], 'Rdec%', e['pct_R_vs_notR_decidable'], 'Sdec%', e['pct_S_vs_notS_decidable'],
              e.get('V_STgroup_x_Sstraddle'), e.get('V_platform_x_Sstraddle'))
    print('   flips', r.get('R_vs_notR_flips_old_to_cur'), 'V st x left', r['V_STgroup_x_leftbound'], 'V st x plat', r['V_STgroup_x_platform'], 'V plat x left', r['V_platform_x_leftbound'])
print(out['st_groups'])
