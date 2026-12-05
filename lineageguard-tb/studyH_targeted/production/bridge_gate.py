import sys,json,re,os,pandas as pd
sys.path.insert(0,'/workspace/tg/prod'); import geno as G
OUT=sys.argv[1] if len(sys.argv)>1 else '/workspace/tg/bridge100'
man=pd.read_csv('/workspace/tg/prod/bridge_manifest.csv')
tr=pd.read_parquet('/workspace/tg/prod/bridge_truth_mutations.parquet')
pr=pd.read_csv('/workspace/tg/prod/bridge_truth_eth_pred.csv').set_index('UNIQUEID').PREDICTION
mp={(r.GENE,r.MUTATION):r.PREDICTION for r in pd.read_csv('/workspace/tg/work/eth_effects_map.csv').itertuples()}
SYN=re.compile(r'^([A-Z!])\d+\1$')
def predict(muts,lds):
    p=[]
    for g,m in muts:
        if g not in ('ethA','fabG1','inhA'): continue
        x=mp.get((g,m))
        if x is None:
            if g=='ethA' and m.endswith('!') and not m.startswith('!'): x='R'
            elif g=='ethA' and ('_del_' in m or '_ins_' in m) and int(m.split('_')[0])>0 and len(m.split('_')[2])%3!=0: x='R'
            elif g=='ethA' and '_del_' in m and len(m.split('_')[2])>=50: x='R'
            elif SYN.match(m): x='S'
            else: x='U'
        p.append(x)
    if any(d['gene']=='ethA' for d in lds): p.append('R')
    return 'R' if 'R' in p else ('U' if 'U' in p else 'S')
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
rows=[];allop=[];allcp=[]
for r in man.itertuples():
    d=f'{OUT}/{r.sample_id}'; st=json.load(open(d+'/status.json')) if os.path.exists(d+'/status.json') else {'state':'missing'}
    c=tr[tr.UNIQUEID==r.UNIQUEID]
    big=c[(c.GENE=='ethA')&~c.IS_NULL&~c.IS_MINOR&(c.MUTATION.str.startswith('del_')|(c.INDEL_LENGTH<=-50))]
    row=dict(sample_id=r.sample_id,UNIQUEID=r.UNIQUEID,stratum=r.stratum,state=st.get('state'),pred_cryptic=pr.get(r.UNIQUEID),cryptic_large_del=';'.join(big.MUTATION.str[:30]))
    if st.get('state')!='done': rows.append(row); continue
    g=json.load(open(d+'/genotype.json'))
    ours={tuple(x.split('@',1)) for x in g['target_mutations']+g['panel_mutations']}
    bad=c[c.IS_NULL|c.IS_MINOR]
    badk={(x.GENE,re.sub(r'[A-Za-z!]$','',x.MUTATION)) for x in bad.itertuples()}
    keep={x for x in ours if (x[0],re.sub(r'[A-Za-z!]$','',x[1])) not in badk}
    cc=c[~c.IS_NULL&~c.IS_MINOR&~c.MUTATION.str.startswith('del_')&~(c.INDEL_LENGTH<=-50)]
    cc=cc[cc.GENE.isin(G.TARGET)|(cc.GENE.isin(G.PANEL)&(cc.GENE_POSITION>0))]
    theirs={(a,b) for a,b in zip(cc.GENE,cc.MUTATION)}
    # drop our calls that are part of a large deletion region (those are G3)
    keep={x for x in keep if not (x[0]=='ethA' and '_del_' in x[1] and len(x[1].split('_')[2])>=50)}
    m,op,cp=compare(keep,theirs)
    tm,top,tcp=compare({x for x in keep if x[0] in G.TARGET},{x for x in theirs if x[0] in G.TARGET})
    lds=g['large_deletions']; det=any(x['gene']=='ethA' for x in lds) or any(x.startswith('ethA@') and '_del_' in x and len(x.split('_')[-1])>=50 for x in g['target_mutations'])
    row.update(matched=m,ours_only='|'.join('@'.join(x) for x in op),cryptic_only='|'.join('@'.join(x) for x in cp),n_ours_only=len(op),n_cryptic_only=len(cp),
        t_matched=tm,t_ours_only=len(top),t_cryptic_only=len(tcp),excluded_null_minor=len(ours)-len(keep),
        pred_ours=predict(ours,lds),large_del_detected=det if len(big) else None,our_large_dels=';'.join(x['name'] for x in lds),
        coll=g['coll_lineage'],gmed=g.get('genome_median_depth'))
    rows.append(row)
df=pd.DataFrame(rows); df.to_csv(f'{OUT}/bridge_gate_per_isolate.csv',index=False)
done=df[df.state=='done']
M=done.matched.sum(); O=done.n_ours_only.sum(); C=done.n_cryptic_only.sum(); N=M+O+C
TM=done.t_matched.sum(); TO=done.t_ours_only.sum(); TC=done.t_cryptic_only.sum()
agree=int((df.pred_ours==df.pred_cryptic).sum())
ld=df[df.cryptic_large_del.fillna('')!='']; ldd=int((ld.large_del_detected==True).sum())
g1=N>=300 and M/N>=0.99; g2=agree>=99; g3=len(ld)>0 and ldd==len(ld)
res=dict(n_isolates=len(df),n_done=len(done),failed=df[df.state!='done'].sample_id.tolist(),
    G1=dict(compared=int(N),matched=int(M),ours_only=int(O),cryptic_only=int(C),concordance=round(M/N,5) if N else None,pass_=bool(g1)),
    G1_target_only=dict(compared=int(TM+TO+TC),matched=int(TM),ours_only=int(TO),cryptic_only=int(TC),concordance=round(TM/(TM+TO+TC),5) if TM+TO+TC else None),
    G2=dict(agree=agree,of=len(df),pass_=bool(g2),discordant=df[df.pred_ours!=df.pred_cryptic][['sample_id','pred_cryptic','pred_ours']].to_dict('records')),
    G3=dict(cryptic_large_del_isolates=len(ld),detected=ldd,pass_=bool(g3),missed=ld[ld.large_del_detected!=True].sample_id.tolist()),
    PASS=bool(g1 and g2 and g3))
json.dump(res,open(f'{OUT}/bridge_gate.json','w'),indent=1,default=str); print(json.dumps(res,indent=1,default=str))
