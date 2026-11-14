"""Run the locked scorer on CRyPTIC's own MUTATIONS rows (5 genes) for a bridge manifest, to separate rule differences from genotyping errors.
Uses CRyPTIC genotype tables only (no phenotype). Usage: scorer_on_cryptic_truth.py MANIFEST TRUTH_PARQUET PRED_CSV OUTPREFIX"""
import sys,os,subprocess,pandas as pd,json
man,trp,prp,out=sys.argv[1:5]
m=pd.read_csv(man); t=pd.read_parquet(trp); pr=pd.read_csv(prp).set_index('UNIQUEID').PREDICTION
t=t[t.UNIQUEID.isin(m.UNIQUEID)&t.GENE.isin(['ethA','ethR','fabG1','inhA','mshA'])].merge(m[['UNIQUEID','sample_id']],on='UNIQUEID')
rows=[dict(isolate_id=r.sample_id,gene=r.GENE,mutation=r.MUTATION,frs='' if pd.isna(r.FRS) else r.FRS,is_null=bool(r.IS_NULL),is_minor=bool(r.IS_MINOR),source='reads') for r in t.itertuples()]
have=set(t.sample_id); rows+=[dict(isolate_id=s,gene='',mutation='',frs='',is_null='',is_minor='',source='reads') for s in m.sample_id if s not in have]
pd.DataFrame(rows).to_csv(out+'_input.tsv',sep='\t',index=False)
env=dict(os.environ,PATH='/workspace/tg/scorer/venv/bin:'+os.environ['PATH'])
r=subprocess.run(['/workspace/tg/scorer/studyh_scorer/score.sh',out+'_input.tsv','--out',out+'_scores.csv'],env=env,capture_output=True,text=True); assert r.returncode==0,r.stderr[-800:]
sc=pd.read_csv(out+'_scores.csv',dtype=str).set_index('isolate_id')
m['stage1_truth']=m.sample_id.map(sc.stage1); m['stage1_variants_truth']=m.sample_id.map(sc.stage1_variants); m['cryptic']=m.UNIQUEID.map(pr)
m['agree_truth_vs_catalogue']=m.stage1_truth.eq('R')==m.cryptic.eq('R')
m.to_csv(out+'_compare.csv',index=False)
print(json.dumps(dict(n=len(m),stage1_truth_R=int(m.stage1_truth.eq('R').sum()),cryptic_R=int(m.cryptic.eq('R').sum()),agree=int(m.agree_truth_vs_catalogue.sum()),
  disagree=m[~m.agree_truth_vs_catalogue][['sample_id','stratum','cryptic','stage1_truth']].to_dict('records')),indent=1))
