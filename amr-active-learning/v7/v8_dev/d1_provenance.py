# v8_dev D1: provenance of recorded labels. Reads metadata columns genome_id, antibiotic, resistant_phenotype, measurement_*,
# testing_standard(_year), SIR, SIR_criterion, MIC_criterion for the 2,259 only; mendeley SIR via usecols=['genome_id','SIR'] (split never loaded).
import pandas as pd, numpy as np, json, math
B='/workspace/lineageguard/al_redesign'
ids=set(pd.read_csv(f'{B}/v7/loco/data/clusters.csv',dtype=str).genome_id)
cols=['genome_id','antibiotic','resistant_phenotype','measurement_sign','measurement_value','measurement_unit','laboratory_typing_method',
      'testing_standard','testing_standard_year','SIR','SIR_criterion','MIC','MIC_criterion']
m=pd.concat([c[c.genome_id.isin(ids)] for c in pd.read_csv(f'{B}/data/AMR_prediction/metadata/metadata_Klebsiella_pneumoniae_checkm.tsv',sep='\t',dtype=str,usecols=cols,chunksize=20000)])
new={'gentamicin':(2,8),'tobramycin':(2,8),'amikacin':(4,16)}; old={'gentamicin':(4,16),'tobramycin':(4,16),'amikacin':(16,64)}
def interval(sign,v):
    v=float(str(v).split("/")[0]); sign=sign if isinstance(sign,str) and sign.strip() else '='
    if sign=='<=': return (0,v)
    if sign=='<': return (0,v/2)
    if sign=='>': return (2*v,1e9)
    if sign=='>=': return (v,1e9)
    return (v,v)
def cat(iv,bp):
    lo,hi=iv; s,r=bp
    if hi<=s: return 'S'
    if lo>=r: return 'R'
    if lo>s and hi<r: return 'I'
    return 'amb'
out={}
for d in new:
    x=m[(m.antibiotic==d)&(m.measurement_unit=='mg/L')&m.measurement_value.notna()]
    x=x[~x.laboratory_typing_method.fillna('').str.contains('disk',case=False)].drop_duplicates('genome_id').copy()
    iv=[interval(s,v) for s,v in zip(x.measurement_sign,x.measurement_value)]
    x['old']=[cat(i,old[d]) for i in iv]; x['new']=[cat(i,new[d]) for i in iv]
    x['rp']=x.resistant_phenotype.map({'susceptible':'S','resistant':'R','intermediate':'I'})
    mk=pd.read_csv(f'{B}/data/mendeley_kp/train_test_split_{d}.tsv',sep='\t',dtype=str,usecols=['genome_id','SIR']).rename(columns={'SIR':'SIR_mendeley'})
    x=x.merge(mk,on='genome_id',how='left')
    r={'n':len(x)}
    for col in ['rp','SIR','SIR_mendeley']:
        ok=x[col].isin(['S','I','R'])
        r[col]=dict(n_nonmissing=int(ok.sum()),eq_old=round(float((x[col]==x.old)[ok].mean()),4) if ok.any() else None,
                    eq_new=round(float((x[col]==x.new)[ok].mean()),4) if ok.any() else None,counts=x[col].fillna('NA').value_counts().to_dict())
    ok=x.SIR.notna()&x.SIR_mendeley.notna(); r['SIR_meta_eq_mendeley']=round(float((x.SIR==x.SIR_mendeley)[ok].mean()),4) if ok.any() else None; r['n_both_SIR']=int(ok.sum())
    ok=x.rp.isin(['S','I','R'])&x.SIR.isin(['S','I','R']); r['rp_eq_SIR']=round(float((x.rp==x.SIR)[ok].mean()),4); r['n_rp_and_SIR']=int(ok.sum())
    r['SIR_criterion']=x.SIR_criterion.fillna('NA').value_counts().head(8).to_dict(); r['MIC_criterion']=x.MIC_criterion.fillna('NA').value_counts().head(8).to_dict()
    r['testing_standard']=(x.testing_standard.fillna('NA')+':'+x.testing_standard_year.fillna('NA')).value_counts().head(8).to_dict()
    r['rp_vs_SIR_crosstab']=pd.crosstab(x.rp.fillna('NA'),x.SIR.fillna('NA')).to_dict()
    out[d]=r
json.dump(out,open(f'{B}/v7/v8_dev/d1_provenance.json','w'),indent=1,default=str); print(json.dumps(out,indent=1,default=str))
