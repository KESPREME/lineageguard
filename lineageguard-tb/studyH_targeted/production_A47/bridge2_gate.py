"""Bridge-2 gate (A47). Pre-specified in BRIDGE2_GATE_PRESPEC.md. Reads no phenotype; CRyPTIC truth = MUTATIONS + catalogue PREDICTIONS (ETH).
Usage: bridge2_gate.py OUTDIR            -> OUTDIR/bridge2_gate.json, OUTDIR/bridge2_gate_per_isolate.csv
       bridge2_gate.py OUTDIR --plan     -> prints/writes the run manifest (primary + activated replacements) only
ETH calls come ONLY from the locked scorer (repo scripts/score_external.py) via env:
  SCORER_CMD        command template with {input} and {output}, e.g. "python /path/repo/scripts/score_external.py --input {input} --output {output}"
  SCORER_STAGE1_COL output column holding the Stage-1 catalogue call;  SCORER_ID_COL (default isolate_id);  SCORER_R_VALUES (default R)
If the scorer is not configured or fails, the gate is BLOCKED (PASS=false). No proxy rule is used."""
import sys,json,re,os,subprocess,shlex,pandas as pd
sys.path.insert(0,'/workspace/tg/prod'); import geno as G
OUT=sys.argv[1]; PLAN='--plan' in sys.argv
P='/workspace/tg/prod'
E=os.environ.get  # path overrides exist only for code-path testing on bridge-1 data
prim=pd.read_csv(E('GATE_PRIMARY',f'{P}/bridge2_manifest.csv')); reps=pd.read_csv(E('GATE_REPS',f'{P}/bridge2_replacements.csv'))
def state(sid):
    d=f'{OUT}/{sid}'
    st=json.load(open(d+'/status.json')) if os.path.exists(d+'/status.json') else {'state':'missing'}
    g=json.load(open(d+'/genotype.json')) if st.get('state')=='done' and os.path.exists(d+'/genotype.json') else None
    return st,g
def qc(sid):
    st,g=state(sid)
    if st.get('state')!='done': return 'not_done' if st.get('state') in ('missing','running','pending') else 'processing_failed'
    return 'pass' if g.get('qc_pass') else 'qc_fail_full_file'
# replacement plan: each primary (sample_id order) that fails QC on the full file activates the next unused replacement of its stratum;
# an activated replacement that fails QC activates the next one. Processing failures are not replaced (they count against G5).
used=[]; sampled=[dict(r._asdict(),role='primary') for r in prim.sort_values('sample_id').itertuples(index=False)]
queue=[s for s in sampled]; i=0
while i<len(queue):
    s=queue[i]; i+=1
    if qc(s['sample_id'])=='qc_fail_full_file':
        pool=reps[(reps.stratum==s['stratum'])&~reps.sample_id.isin(used)].sort_values('replacement_rank')
        if len(pool):
            r=pool.iloc[0]; used.append(r.sample_id); n=dict(r.drop('replacement_rank').to_dict(),role=f"replacement_for:{s['sample_id']}"); sampled.append(n); queue.append(n)
runm=pd.DataFrame(sampled)[['sample_id','kind','runs','genome_id','UNIQUEID','stratum','lineage','role']]
runm.to_csv(f'{OUT}/bridge2_run_manifest.csv',index=False)
if PLAN: print(len(runm),'rows;',len(used),'replacements activated'); sys.exit(0)
tr=pd.read_parquet(E('GATE_TRUTH',f'{P}/bridge2_truth_mutations.parquet'))
pr=pd.read_csv(E('GATE_PRED',f'{P}/bridge2_truth_eth_pred.csv')).set_index('UNIQUEID').PREDICTION
def ikey(g,m): x=m.split('_'); return (g,x[1],len(x[2]),int(x[0]))
def compare(ours,theirs):
    o,t=set(ours),set(theirs); ex=o&t
    oi=[x for x in o-t if '_' in x[1]]; ti=[x for x in t-o if '_' in x[1]]; fo=set(); ft=set()
    for a in oi:
        for b in ti:
            if b in ft: continue
            ka,kb=ikey(*a),ikey(*b)
            if ka[:3]==kb[:3] and abs(ka[3]-kb[3])<=10: fo.add(a); ft.add(b); break
    return len(ex)+len(fo),sorted(o-t-fo),sorted(t-o-ft)
rows=[]
for r in runm.itertuples():
    st,g=state(r.sample_id); q=qc(r.sample_id); c=tr[tr.UNIQUEID==r.UNIQUEID]
    big=c[c.GENE.isin(G.TARGET)&~c.IS_NULL&~c.IS_MINOR&(c.MUTATION.str.startswith('del_')|(c.INDEL_LENGTH<=-50))]
    row=dict(sample_id=r.sample_id,UNIQUEID=r.UNIQUEID,stratum=r.stratum,role=r.role,qc=q,pred_cryptic=pr.get(r.UNIQUEID),
             cryptic_large_del=';'.join(big.GENE+'@'+big.MUTATION.str[:30]))
    if g: row.update(full_file_retry=bool(g.get('full_file_retry')),whole_mode=bool(g.get('whole_mode')),pairing_fallback=bool(g.get('pairing_fallback')),
                     mixed_sites_report_only=g.get('genome_mixed_sites_015_085'),coll=g.get('coll_lineage'),qc_reasons=';'.join(g.get('qc_reasons',[])))
    if q!='pass': rows.append(row); continue
    ours={tuple(x.split('@',1)) for x in g['target_mutations']+g['panel_mutations']}
    bad=c[c.IS_NULL|c.IS_MINOR]; badk={(x.GENE,re.sub(r'[A-Za-z!]$','',x.MUTATION)) for x in bad.itertuples()}
    keep={x for x in ours if (x[0],re.sub(r'[A-Za-z!]$','',x[1])) not in badk}
    keep={x for x in keep if not ('_del_' in x[1] and len(x[1].split('_')[2])>=50)}
    cc=c[~c.IS_NULL&~c.IS_MINOR&~c.MUTATION.str.startswith('del_')&~(c.INDEL_LENGTH<=-50)]
    cc=cc[cc.GENE.isin(G.TARGET)|(cc.GENE.isin(G.PANEL)&(cc.GENE_POSITION>0))]
    theirs={(a,b) for a,b in zip(cc.GENE,cc.MUTATION)}
    m,op,cp=compare(keep,theirs)
    tm,top,tcp=compare({x for x in keep if x[0] in G.TARGET},{x for x in theirs if x[0] in G.TARGET})
    lds=g['large_deletions']; det=[]
    for gene in sorted(set(big.GENE)):
        det.append(any(x['gene']==gene for x in lds) or any(x.startswith(gene+'@') and '_del_' in x and len(x.split('_')[-1])>=50 for x in g['target_mutations']))
    row.update(matched=m,ours_only='|'.join('@'.join(x) for x in op),cryptic_only='|'.join('@'.join(x) for x in cp),n_ours_only=len(op),n_cryptic_only=len(cp),
               t_matched=tm,t_ours_only=len(top),t_cryptic_only=len(tcp),t_ours_only_list='|'.join('@'.join(x) for x in top),t_cryptic_only_list='|'.join('@'.join(x) for x in tcp),
               excluded_null_minor=len(ours)-len(keep),n_cryptic_large_del_genes=len(det),n_detected_large_del_genes=sum(det),
               our_large_dels=';'.join(x['name'] for x in lds),our_large_del_tokens=';'.join(e['gene']+'@'+(e['token'] or 'none')[:24] for e in g.get('large_deletion_tokens',[])))
    rows.append(row)
df=pd.DataFrame(rows); ok=df[df.qc=='pass'].copy()
# ---- locked scorer (Stage-1 catalogue call) ----
scorer=dict(status='BLOCKED_SCORER_UNAVAILABLE')
cmd=os.environ.get('SCORER_CMD'); col=os.environ.get('SCORER_STAGE1_COL'); idc=os.environ.get('SCORER_ID_COL','isolate_id'); Rv=set(os.environ.get('SCORER_R_VALUES','R').split(','))
mtmp=f'{OUT}/_bridge2_scorer_manifest.csv'
runm.assign(cohort='bridge2')[['sample_id','kind','runs','genome_id','cohort']][runm.sample_id.isin(ok.sample_id)].to_csv(mtmp,index=False)
subprocess.run([sys.executable,f'{P}/build_genotype_table.py',OUT,mtmp],check=True,capture_output=True)
if cmd and col:
    so=f'{OUT}/bridge2_scorer_output.tsv'
    r=subprocess.run(cmd.format(input=f'{OUT}/scorer_input_long.tsv',output=so),shell=True,capture_output=True,text=True)
    if r.returncode==0 and os.path.exists(so):
        sc=pd.read_csv(so,sep=None,engine='python',dtype=str)
        # same locked scorer on CRyPTIC's own MUTATIONS rows (5 genes, with FRS/null/minor flags) for the same isolates
        tt=tr[tr.UNIQUEID.isin(ok.UNIQUEID)&tr.GENE.isin(G.TARGET)].merge(ok[['UNIQUEID','sample_id']],on='UNIQUEID')
        trows=[dict(isolate_id=r.sample_id,gene=r.GENE,mutation=r.MUTATION,frs='' if pd.isna(r.FRS) else r.FRS,is_null=bool(r.IS_NULL),is_minor=bool(r.IS_MINOR),source='reads') for r in tt.itertuples()]
        trows+=[dict(isolate_id=x,gene='',mutation='',frs='',is_null='',is_minor='',source='reads') for x in ok.sample_id if x not in set(tt.sample_id)]
        ti=f'{OUT}/bridge2_cryptic_truth_scorer_input.tsv'; to=f'{OUT}/bridge2_cryptic_truth_scores.tsv'; pd.DataFrame(trows).to_csv(ti,sep='\t',index=False)
        r2=subprocess.run(cmd.format(input=ti,output=to),shell=True,capture_output=True,text=True)
        st2=pd.read_csv(to,sep=None,engine='python',dtype=str).set_index(idc)[col] if r2.returncode==0 and os.path.exists(to) else None
        if col in sc and idc in sc and st2 is not None:
            s1=sc.set_index(idc)[col]; ok['stage1_ours']=ok.sample_id.map(s1); ok['stage1_cryptic_genotype']=ok.sample_id.map(st2)
            ok['ours_R']=ok.stage1_ours.isin(Rv); ok['truthgeno_R']=ok.stage1_cryptic_genotype.isin(Rv); ok['cryptic_R']=ok.pred_cryptic.eq('R')   # R vs non-R (U, S, rule_negative = non-R)
            scorer=dict(status='OK',cmd=cmd,stage1_col=col,r_values=sorted(Rv),missing_calls=int(ok.stage1_ours.isna().sum()+ok.stage1_cryptic_genotype.isna().sum()))
        else: scorer=dict(status='BLOCKED_SCORER_OUTPUT_COLUMNS',columns=list(sc.columns))
    else: scorer=dict(status='BLOCKED_SCORER_FAILED',rc=r.returncode,stderr=r.stderr[-800:])
df=df.merge(ok[['sample_id']+[c for c in ('stage1_ours','stage1_cryptic_genotype','ours_R','truthgeno_R','cryptic_R') if c in ok]],on='sample_id',how='left')
df.to_csv(f'{OUT}/bridge2_gate_per_isolate.csv',index=False)
M=ok.matched.sum(); O=ok.n_ours_only.sum(); C=ok.n_cryptic_only.sum(); N=M+O+C
TM=ok.t_matched.sum(); TO=ok.t_ours_only.sum(); TC=ok.t_cryptic_only.sum(); TN=TM+TO+TC
LD=ok.n_cryptic_large_del_genes.sum(); LDD=ok.n_detected_large_del_genes.sum()
nq=int((df.qc=='pass').sum()); ns=len(df)
res=dict(prespec='BRIDGE2_GATE_PRESPEC.md',n_sampled=ns,n_qc_pass=nq,replacements_used=used,qc_status=df.qc.value_counts().to_dict(),
  G1_overall=dict(compared=int(N),matched=int(M),ours_only=int(O),cryptic_only=int(C),agreement=round(M/N,5) if N else None,pass_=bool(N>=300 and M/N>=0.99)),
  G2_five_gene=dict(compared=int(TN),matched=int(TM),ours_only=int(TO),cryptic_only=int(TC),agreement=round(TM/TN,5) if TN else None,pass_=bool(TN and TM/TN>=0.98)),
  G4_large_deletion_recall=dict(cryptic_large_del_gene_events=int(LD),detected=int(LDD),pass_=bool(LD>0 and LDD==LD),
      missed=ok[ok.n_detected_large_del_genes<ok.n_cryptic_large_del_genes].sample_id.tolist()),
  G5_qc=dict(sampled=ns,qc_pass=nq,frac=round(nq/ns,5),pass_=bool(nq/ns>=0.98)),scorer=scorer,
  report_only=dict(full_file_retry=df[df.get('full_file_retry',False)==True].sample_id.tolist() if 'full_file_retry' in df else [],
      genome_ordered_whole_mode=df[(df.get('whole_mode',False)==True)&(df.get('full_file_retry',False)!=True)].sample_id.tolist() if 'whole_mode' in df else [],
      pairing_fallback=df[df.get('pairing_fallback',False)==True].sample_id.tolist() if 'pairing_fallback' in df else [],
      mixed_sites_median=float(ok.mixed_sites_report_only.median()) if len(ok) else None))
if scorer['status']=='OK':
    a=int((ok.ours_R==ok.truthgeno_R).sum()); c=int((ok.ours_R==ok.cryptic_R).sum()); c2=int((ok.truthgeno_R==ok.cryptic_R).sum())
    res['G3_eth_catalogue']=dict(definition='locked Stage-1 on our genotypes vs locked Stage-1 on CRyPTIC genotypes (R vs non-R)',
        agree=a,of=len(ok),agreement=round(a/len(ok),5),pass_=bool(a/len(ok)>=0.99 and scorer['missing_calls']==0),
        discordant=ok[ok.ours_R!=ok.truthgeno_R][['sample_id','stage1_ours','stage1_cryptic_genotype','pred_cryptic']].to_dict('records'))
    res['report_only']['stage1_vs_cryptic_catalogue']=dict(ours_agree=c,cryptic_genotype_agree=c2,of=len(ok),
        rule_difference_isolates=ok[ok.truthgeno_R!=ok.cryptic_R][['sample_id','stage1_cryptic_genotype','pred_cryptic']].to_dict('records'))
else: res['G3_eth_catalogue']=dict(pass_=False,status=scorer['status'])
gs=[res[k]['pass_'] for k in ('G1_overall','G2_five_gene','G3_eth_catalogue','G4_large_deletion_recall','G5_qc')]
res['PASS']=bool(all(gs)); res['VERDICT']='PASS' if all(gs) else ('BLOCKED' if scorer['status']!='OK' and all(gs[:2]+gs[3:]) else 'FAIL')
res['one_shot_rule']='If VERDICT is FAIL, Study H is exploratory; no further pipeline iteration for confirmatory claims (A47).'
json.dump(res,open(f'{OUT}/bridge2_gate.json','w'),indent=1,default=str); print(json.dumps(res,indent=1,default=str))
