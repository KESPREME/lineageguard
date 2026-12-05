import sys,json,re,gzip,pandas as pd
sys.path.insert(0,'/workspace/tg/work'); import annotate as A
mp={(r.GENE,r.MUTATION):r.PREDICTION for r in pd.read_csv('/workspace/tg/work/eth_effects_map.csv').itertuples()}
ETHG={'ethA','fabG1','inhA'}
def predict(muts):
    pr=[]
    for g,m in muts:
        if g not in ETHG: continue
        p=mp.get((g,m))
        if p is None:
            if g=='ethA' and (m.endswith('!') and not m.startswith('!')) : p='R'   # ethA premature stop: LoF expert rule
            elif g=='ethA' and ('_del_' in m or '_ins_' in m) and int(m.split('_')[0])>0 and len(m.split('_')[2])%3!=0: p='R'  # frameshift
            elif re.match(r'^([A-Z!])\d+\1$',m): p='S'
            else: p='U'
        pr.append(p)
    return 'R' if 'R' in pr else ('U' if 'U' in pr else 'S')
def norm_indel(g,m):
    x=m.split('_'); return (g,x[1],len(x[2]),int(x[0]))
def match(ours,theirs):
    o=set(ours); t=set(theirs)
    exact=o&t; oi=[x for x in o-t if '_' in x[1]]; ti=[x for x in t-o if '_' in x[1]]
    fuzzy=set()
    for a in oi:
        na=norm_indel(*a)
        for b in ti:
            nb=norm_indel(*b)
            if na[:3]==nb[:3] and abs(na[3]-nb[3])<=10: fuzzy.add((a,b))
    fo={a for a,b in fuzzy}; ft={b for a,b in fuzzy}
    return exact,fuzzy,o-t-fo,t-o-ft
if __name__=='__main__':
    b=pd.read_csv('/workspace/tg/work/bridge_pick.csv')
    cm=pd.read_parquet('/workspace/tg/work/cryptic_target_mut.parquet')
    pr=pd.read_parquet('/workspace/lineageguard/data_g/PREDICTIONS.parquet'); pr=pr.reset_index() if 'UNIQUEID' not in pr else pr
    pr=pr[pr.DRUG=='ETH'].set_index('UNIQUEID').PREDICTION
    rows=[]
    for r in b.itertuples():
        f=f'/workspace/tg/bridge/{r.run_accession}/regions_all.vcf.gz'
        try: s,i,mx=A.read_vcf(f)
        except FileNotFoundError: continue
        ours={x for x in A.gene_mutations(s,i)}
        c=cm[cm.UNIQUEID==r.UNIQUEID]
        nulls=c[c.IS_NULL]; minors=c[c.IS_MINOR]
        cc=c[(~c.IS_NULL)&(~c.IS_MINOR)&(~c.MUTATION.str.startswith('del_'))]
        theirs={(g,m) for g,m in zip(cc.GENE,cc.MUTATION)}
        # drop our calls that fall on CRyPTIC null codons/positions (not comparable)
        nullkeys={(g,re.sub(r'[A-Z!]$','',m)) for g,m in zip(nulls.GENE,nulls.MUTATION)}
        ours_c={x for x in ours if (x[0],re.sub(r'[A-Z!a-z]$','',x[1])) not in nullkeys}
        ex,fz,fp,fn=match(ours_c,theirs)
        rows.append(dict(run=r.run_accession,lineage=r.SUBLINEAGE,coll=A.lineage(s),n_cryptic=len(theirs),n_ours=len(ours_c),exact=len(ex),indel_fuzzy=len(fz),
            ours_only=sorted('%s@%s'%x for x in fp),cryptic_only=sorted('%s@%s'%x for x in fn),cryptic_null_rows=len(nulls),cryptic_minor_rows=len(minors),
            cryptic_large_del=sorted(cc.MUTATION[c.MUTATION.str.startswith('del_')].tolist()) if False else sorted(c[c.MUTATION.str.startswith('del_')].MUTATION.tolist()),
            our_mixed_sites=len(mx),pred_cryptic=pr.get(r.UNIQUEID),pred_ours=predict(ours)))
    print(json.dumps(rows,indent=1))
    json.dump(rows,open('/workspace/tg/work/bridge_compare.json','w'),indent=1)
