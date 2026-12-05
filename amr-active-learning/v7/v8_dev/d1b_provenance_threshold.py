# v8_dev D1b: which binary MIC threshold reproduces the Yu SIR column, by SIR_criterion. Decidable rows only. 2,259 genomes only.
import pandas as pd, numpy as np, json, math
B='/workspace/lineageguard/al_redesign'
L=pd.read_csv(f'{B}/v7/loco/data/mic_intervals_eval2259.csv',dtype={'genome_id':str})
ids=set(L.genome_id)
m=pd.concat([c[c.genome_id.isin(ids)] for c in pd.read_csv(f'{B}/data/AMR_prediction/metadata/metadata_Klebsiella_pneumoniae_checkm.tsv',sep='\t',dtype=str,usecols=['genome_id','antibiotic','SIR','SIR_criterion','resistant_phenotype'],chunksize=20000)])
out={}
for d in ['gentamicin','tobramycin','amikacin']:
    x=L[L.drug==d].merge(m[m.antibiotic==d].drop_duplicates('genome_id'),on='genome_id',how='inner')
    r={}
    for crit in ['eucast','clsi','ALL']:
        s=x if crit=='ALL' else x[x.SIR_criterion==crit]
        res={}
        for t in [1,2,4,8,16,32,64]:
            c=math.log2(t)-1; y=np.where(s.lo>=c,1.0,np.where(s.hi<=c,0.0,np.nan)); ok=~np.isnan(y)
            res[f'R_iff_MIC>={t}']=dict(n=int(ok.sum()),agree=round(float(((s.SIR=='R').astype(float).values==y)[ok].mean()),4))
        rp=s.resistant_phenotype.map({'susceptible':'S','resistant':'R','intermediate':'I'})
        res['recorded_I_mapped_to_SIR']=s[rp=='I'].SIR.value_counts().to_dict()
        r[crit]=dict(n=len(s),**res)
    out[d]=r
json.dump(out,open(f'{B}/v7/v8_dev/d1b_provenance_threshold.json','w'),indent=1); print(json.dumps(out,indent=1))
