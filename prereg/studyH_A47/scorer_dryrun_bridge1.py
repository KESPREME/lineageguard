"""A47 pre-spec dev check on bridge-1 (seed 20261114, already failed, unblinded CRyPTIC data): locked scorer Stage-1 vs CRyPTIC ETH catalogue prediction (R vs non-R)."""
import subprocess,sys,os,pandas as pd,json
W='/tmp/qc_b1'; P='/workspace/tg/prod'
man=pd.read_csv(f'{P}/bridge_manifest.csv')
man.assign(cohort='bridge1')[['sample_id','kind','runs','genome_id','cohort']].to_csv(W+'/m.csv',index=False)
subprocess.run([sys.executable,f'{P}/build_genotype_table.py',W,W+'/m.csv'],check=True,capture_output=True)
inp=W+'/scorer_input_long.tsv'; out=W+'/scores.csv'
env=dict(os.environ,PATH='/workspace/tg/scorer/venv/bin:'+os.environ['PATH'])
r=subprocess.run(['/workspace/tg/scorer/studyh_scorer/score.sh',inp,'--out',out],env=env,capture_output=True,text=True)
print('scorer rc',r.returncode,r.stderr[-1500:]); assert r.returncode==0
sc=pd.read_csv(out,dtype=str)
pr=pd.read_csv(f'{P}/bridge_truth_eth_pred.csv').set_index('UNIQUEID').PREDICTION
q=pd.read_csv(f'{P}/qc_rule_bridge1.csv').set_index('sample_id')
tr=pd.read_parquet(f'{P}/bridge_truth_mutations.parquet')
d=man[['sample_id','UNIQUEID','stratum']].merge(sc[['isolate_id','stage1','stage1_variants','score_fitch','stage2_fitch']],left_on='sample_id',right_on='isolate_id',how='left')
d['cryptic']=d.UNIQUEID.map(pr); d['ours_R']=d.stage1.eq('R'); d['cryptic_R']=d.cryptic.eq('R'); d['agree']=d.ours_R==d.cryptic_R
d['QC_new']=d.sample_id.map(q.QC_new); d['data']=d.sample_id.map(q.data)
def cm(u):
    c=tr[(tr.UNIQUEID==u)&tr.GENE.isin(['ethA','ethR','inhA','fabG1','mshA'])&~tr.IS_NULL&~tr.IS_MINOR]
    return ';'.join(c.GENE+'@'+c.MUTATION.str[:24])
inpdf=pd.read_csv(inp,sep='\t',dtype=str).fillna('')
d['our_calls']=d.sample_id.map(lambda s:';'.join((inpdf[inpdf.isolate_id==s].gene+'@'+inpdf[inpdf.isolate_id==s].mutation.str[:24]).tolist()))
d['cryptic_calls']=d.UNIQUEID.map(cm)
d.to_csv(f'{P}/scorer_dryrun_bridge1.csv',index=False)
res=dict(n=len(d),scored=int(d.stage1.notna().sum()),agree_all=int(d.agree.sum()),
  qc_pass=int(d.QC_new.sum()),agree_qc_pass=int(d[d.QC_new].agree.sum()),
  ours_R=int(d.ours_R.sum()),cryptic_R=int(d.cryptic_R.sum()),cryptic_counts=d.cryptic.value_counts().to_dict(),
  disagreements=d[~d.agree][['sample_id','data','QC_new','cryptic','stage1','stage1_variants','our_calls','cryptic_calls']].to_dict('records'))
json.dump(res,open(f'{P}/scorer_dryrun_bridge1.json','w'),indent=1,default=str); print(json.dumps(res,indent=1,default=str))
