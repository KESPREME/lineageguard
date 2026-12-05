# Descriptive, label-derived stats on the 856 Kp genomes that are 'training'/'val' in EVERY Yu split
# (never in any clade_<k>, hence never in any v6 held-out clade / T'). No model is fit.
import pandas as pd,glob,os,json,numpy as np,itertools
d='data/AMR_prediction/clade_split/Klebsiella_pneumoniae'
S=pd.concat([pd.read_csv(f,sep='\t',dtype=str) for f in glob.glob(d+'/train_test_split_*.tsv')])
g=S.groupby('genome_id').split.agg(set)
dev=set(g[g.apply(lambda s:s<={'training','val'})].index)
m=pd.read_csv('data/AMR_prediction/metadata/metadata_Klebsiella_pneumoniae_checkm.tsv',sep='\t',dtype=str)
m=m[m.genome_id.isin(dev)]
out={'n_dev_genomes':len(dev),'n_dev_with_metadata':int(m.genome_id.nunique())}
# pan matrix coverage
pm=json.load(open('pilot_v51/cache_kp/pan_meta.json'))['genome_ids']
devg={x.rstrip('0').rstrip('.') for x in dev}
out['dev_in_pan_matrix']=len(devg&set(pm))
out['dev_with_amrfinder']=sum(os.path.exists(f'pilot_v51/amrfinder/tsv/kp_{x}.tsv') for x in devg)
# --- breakpoint reclassification (CLSI M100-Ed33 aminoglycosides; M100-S32 pip-tazo) ---
new={'gentamicin':(2,8),'tobramycin':(2,8),'amikacin':(4,16),'piperacillin_tazobactam':(8,32)}
old={'gentamicin':(4,16),'tobramycin':(4,16),'amikacin':(16,64),'piperacillin_tazobactam':(16,128)}
def interval(sign,v):
    v=float(str(v).split("/")[0])
    if sign in('<=',): return (0,v)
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
bpres={}
for drug in new:
    x=m[(m.antibiotic==drug)&(m.measurement_unit=='mg/L')&m.measurement_value.notna()].drop_duplicates('genome_id')
    x=x[x.laboratory_typing_method.fillna('mic').str.contains('mic|dilution|vitek|agar',case=False)|x.laboratory_typing_method.isna()]
    ivs=[interval(s if isinstance(s,str) else '=',v) for s,v in zip(x.measurement_sign,x.measurement_value)]
    co=[cat(i,old[drug]) for i in ivs]; cn=[cat(i,new[drug]) for i in ivs]
    t=pd.crosstab(pd.Series(co,name='old'),pd.Series(cn,name='new'))
    bpres[drug]={'n_mic':len(x),'recorded_phenotype':x.resistant_phenotype.value_counts().to_dict(),'old_vs_new':t.to_dict()}
out['breakpoint_reclass']=bpres
# --- cross-drug phenotype association (binary R vs S, recorded phenotype; I dropped) ---
lab=m[m.resistant_phenotype.isin(['resistant','susceptible'])].drop_duplicates(['genome_id','antibiotic'])
W=lab.pivot(index='genome_id',columns='antibiotic',values='resistant_phenotype').eq('resistant').where(lab.pivot(index='genome_id',columns='antibiotic',values='resistant_phenotype').notna())
targets=['cefoxitin','piperacillin_tazobactam','cefepime','tetracycline','amikacin','meropenem']
assoc={}
for t in targets:
    best=[]
    for dname in W.columns:
        if dname==t: continue
        sub=W[[t,dname]].dropna()
        if len(sub)<100: continue
        y=sub[t].astype(bool); p=sub[dname].astype(bool)
        if y.sum()<20 or (~y).sum()<20: continue
        sens=(p&y).sum()/y.sum(); spec=(~p&~y).sum()/(~y).sum()
        best.append((round((sens+spec)/2,3),dname,len(sub),int(y.sum())))
    best.sort(reverse=True); assoc[t]=best[:4]
out['single_drug_balanced_accuracy_top4']=assoc
json.dump(out,open('v7/desc_stats_dev856.json','w'),indent=1,default=str)
print(json.dumps(out,indent=1,default=str))
# agreement of recorded phenotype vs old-CLSI re-interpretation of the recorded MIC
agree={}
for drug in new:
    x=m[(m.antibiotic==drug)&(m.measurement_unit=='mg/L')&m.measurement_value.notna()].drop_duplicates('genome_id')
    ivs=[interval(s if isinstance(s,str) else '=',v) for s,v in zip(x.measurement_sign,x.measurement_value)]
    x=x.assign(old=[cat(i,old[drug]) for i in ivs],new=[cat(i,new[drug]) for i in ivs])
    r=x[x.resistant_phenotype.notna()]
    rec=r.resistant_phenotype.map({'susceptible':'S','resistant':'R','intermediate':'I'})
    agree[drug]={'n_with_recorded':len(r),'recorded_eq_oldCLSI':int((rec==r.old).sum()),'recorded_eq_newCLSI':int((rec==r.new).sum()),
      'old_totals':x.old.value_counts().to_dict(),'new_totals':x.new.value_counts().to_dict(),
      'standards':(r.testing_standard.fillna('NA')+':'+r.testing_standard_year.fillna('NA')).value_counts().head(5).to_dict()}
print(json.dumps(agree,indent=1))
out['recorded_vs_reinterpreted']=agree
json.dump(out,open('v7/desc_stats_dev856.json','w'),indent=1,default=str)
