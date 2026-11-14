"""Evaluate candidate A47 QC rules on bridge-1 (seed 20261114; unblinded CRyPTIC dev data). Full-file data used where it exists."""
import sys,os,json,glob,shutil,types,statistics as st,subprocess,pandas as pd
sys.argv=['x']; sys.path.insert(0,'/workspace/tg'); sys.path.insert(0,'/workspace/tg/prod')
import run_batch as R, geno as G
SM='/workspace/tg/smoke_a47'; full={}
for o in ('out','out2','out3'):
    for d in glob.glob(f'{SM}/{o}/ERR*'):
        if os.path.exists(d+'/genotype.json'): full[os.path.basename(d)]=d
W='/tmp/qc_b1'; shutil.rmtree(W,ignore_errors=True); os.makedirs(W)
man=pd.read_csv('/workspace/tg/prod/bridge_manifest.csv')
regs=[(int(l.split()[1]),int(l.split()[2])) for l in open('/workspace/tg/ref/regions.bed')]
args=types.SimpleNamespace(min_frs=0.75,min_alt=5,depth=60,out=W)
rows=[]
for sid in man.sample_id:
    src=full.get(sid,f'/workspace/tg/bridge100/{sid}'); shutil.copytree(src,f'{W}/{sid}')
    m=json.load(open(f'{W}/{sid}/metrics.json')); S=R.Sample({'sample_id':sid},W); g=R.genotype(S,'reads',args,m)
    dep=G.read_depth(f'{W}/{sid}/regions_depth.tsv.gz'); gmed=g['genome_median_depth']
    ld=G.large_deletions(dep,gmed); ex=set()
    for x in ld: ex.update(range(x['start'],x['end']+1))
    for e in g['large_deletion_tokens']:
        if e['kind'].startswith('resolved'): ex.update(range(e['d1'],e['d2']+1))
    assert abs(g['target_region_frac_ge5x']-sum(1 for a_,b_ in regs for p in range(a_+1,b_+1) if dep.get(p,0)>=5 or p in ex)/sum(b_-a_ for a_,b_ in regs))<1e-4
    ps=[p for a,b in regs for p in range(a+1,b+1)]
    tb=sum(1 for p in ps if dep.get(p,0)>=5 or p in ex)/len(ps)
    tb_noex=sum(1 for p in ps if dep.get(p,0)>=5)/len(ps)
    g['qc_pass']=True; json.dump(g,open(f'{W}/{sid}/genotype.json','w'))
    rows.append(dict(sample_id=sid,data='full_file' if sid in full else 'capped',whole_mode=g.get('whole_mode'),genome_b5=g['genome_frac_ge5x'],
        target_b5=round(tb,5),target_b5_no_exempt=round(tb_noex,5),genome_median=gmed,target_median=g['target_median_depth'],lineage=g['coll_lineage'],
        mixed=g.get('genome_mixed_sites_015_085')))
df=pd.DataFrame(rows)
reps=man.head(0).assign(replacement_rank=[]); reps.to_csv(W+'/reps.csv',index=False)
env=dict(os.environ,GATE_PRIMARY='/workspace/tg/prod/bridge_manifest.csv',GATE_REPS=W+'/reps.csv',GATE_TRUTH='/workspace/tg/prod/bridge_truth_mutations.parquet',GATE_PRED='/workspace/tg/prod/bridge_truth_eth_pred.csv')
env.pop('SCORER_CMD',None)
subprocess.run([sys.executable,'/workspace/tg/prod/bridge2_gate.py',W],env=env,check=True,capture_output=True)
pi=pd.read_csv(W+'/bridge2_gate_per_isolate.csv')[['sample_id','matched','t_matched','t_ours_only','t_cryptic_only','t_ours_only_list','t_cryptic_only_list','n_ours_only','n_cryptic_only','cryptic_only','n_cryptic_large_del_genes','n_detected_large_del_genes']]
df=df.merge(pi,on='sample_id')
df['Q1']=df.genome_b5>=0.90; df['Q2']=df.target_b5>=0.98; df['Q3']=df.genome_median>=15; df['QC_new']=df.Q1&df.Q2&df.Q3
df['QC_old']=(df.genome_b5>=0.95)&(df.target_median>=30)
df.to_csv('/workspace/tg/prod/qc_rule_bridge1.csv',index=False)
def q(s): return dict(min=float(s.min()),p5=float(s.quantile(.05)),p25=float(s.quantile(.25)),median=float(s.median()),p75=float(s.quantile(.75)),max=float(s.max()))
out=dict(n=len(df),data_sources=df.data.value_counts().to_dict(),full_file_runs=sorted(full),
  dist=dict(genome_b5=q(df.genome_b5),target_b5=q(df.target_b5),genome_median=q(df.genome_median),target_median=q(df.target_median)),
  fails=dict(Q1=int((~df.Q1).sum()),Q2=int((~df.Q2).sum()),Q3=int((~df.Q3).sum()),combined=int((~df.QC_new).sum()),old_rule=int((~df.QC_old).sum())),
  fail_lists=dict(Q1=df[~df.Q1].sample_id.tolist(),Q2=df[~df.Q2].sample_id.tolist(),Q3=df[~df.Q3].sample_id.tolist(),old=df[~df.QC_old].sample_id.tolist()),
  lowest=df.sort_values('target_b5').head(6)[['sample_id','data','genome_b5','target_b5','target_b5_no_exempt','genome_median','target_median']].to_dict('records'),
  five_gene_discordant_all=df[(df.t_ours_only+df.t_cryptic_only)>0][['sample_id','data','QC_new','t_ours_only_list','t_cryptic_only_list']].to_dict('records'),
  overall_discordant_all=df[(df.n_ours_only+df.n_cryptic_only)>0][['sample_id','data','QC_new','cryptic_only']].to_dict('records'),
  passing=dict(n=int(df.QC_new.sum()),overall=dict(matched=int(df[df.QC_new].matched.sum()),ours_only=int(df[df.QC_new].n_ours_only.sum()),cryptic_only=int(df[df.QC_new].n_cryptic_only.sum())),
      five_gene=dict(matched=int(df[df.QC_new].t_matched.sum()),ours_only=int(df[df.QC_new].t_ours_only.sum()),cryptic_only=int(df[df.QC_new].t_cryptic_only.sum()))),
  all100=dict(overall=dict(matched=int(df.matched.sum()),ours_only=int(df.n_ours_only.sum()),cryptic_only=int(df.n_cryptic_only.sum())),five_gene=dict(matched=int(df.t_matched.sum()),ours_only=int(df.t_ours_only.sum()),cryptic_only=int(df.t_cryptic_only.sum()))),
  large_del=dict(events=int(df.n_cryptic_large_del_genes.sum()),detected=int(df.n_detected_large_del_genes.sum())),
  G5_projected=round(df.QC_new.mean(),4))
json.dump(out,open('/workspace/tg/prod/qc_rule_bridge1.json','w'),indent=1,default=str); print(json.dumps(out,indent=1,default=str))
