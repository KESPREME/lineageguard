# Label-free cluster counts for the 2,259 Kp genomes with AMRFinderPlus TSVs.
# Reads ONLY genome_id, ST, fastbaps and the 7 MLST allele columns. No AST column, no split file, no clade_k assignment.
import pandas as pd, numpy as np, os, json
ids = sorted(f[3:-4] for f in os.listdir('pilot_v51/amrfinder/tsv') if f.startswith('kp_') and f.endswith('.tsv'))
cols = ['pgi','phoE','mdh','gapA','tonB','rpoB','infB']
m1 = pd.read_csv('data/mendeley_kp/metadata_checkm.csv', sep='\t', dtype=str, usecols=['genome_id','ST','fastbaps']).drop_duplicates('genome_id')
m2 = pd.read_csv('data/AMR_prediction/metadata/metadata_Klebsiella_pneumoniae_checkm.tsv', sep='\t', dtype=str, usecols=['genome_id','ST']+cols).drop_duplicates('genome_id')
a = m2[m2.genome_id.isin(ids)].copy(); b = m1[m1.genome_id.isin(ids)]
out = {'n_genomes': len(ids), 'n_with_metadata': len(a)}
for name, vc in (('ST', a.ST.value_counts()), ('fastbaps', b.fastbaps.value_counts())):
    out[name] = {'distinct': int(len(vc)), **{f'ge{t}': [int((vc>=t).sum()), int(vc[vc>=t].sum())] for t in (10,20,30,50,100)}}
prof = a[a.ST!='0.0'].dropna(subset=cols).drop_duplicates('ST').set_index('ST')[cols]
sts = list(prof.index); P = prof.values; parent = {s:s for s in sts}
def f(x):
    while parent[x]!=x: parent[x]=parent[parent[x]]; x=parent[x]
    return x
for i in range(len(sts)):
    for j in np.where((P[i]!=P[i+1:]).sum(1)==1)[0]: parent[f(sts[i])]=f(sts[i+1+j])
cc = a[a.ST!='0.0'].ST.map(f); vc = cc.value_counts()
out['SLV_groups'] = {'distinct': int(len(vc)), **{f'ge{t}': [int((vc>=t).sum()), int(vc[vc>=t].sum())] for t in (10,20,30,50,100)},
                     'sizes_ge20': [int(x) for x in vc[vc>=20].values], 'n_ST_unassigned': int((a.ST=='0.0').sum())}
json.dump(out, open('v7/clusters_labelfree.json','w'), indent=1); print(json.dumps(out))
