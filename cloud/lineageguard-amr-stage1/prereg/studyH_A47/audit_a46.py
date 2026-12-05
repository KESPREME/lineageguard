# Audit of seed-20261114 bridge on existing files only (no downloads of reads).
import sys,json,re,os,gzip,pandas as pd,subprocess
sys.path.insert(0,'/workspace/tg/prod'); import geno as G
sys.argv=[sys.argv[0],'/workspace/tg/bridge100']
import importlib.util
spec=importlib.util.spec_from_file_location('bg','/workspace/tg/prod/bridge_gate.py')
src=open('/workspace/tg/prod/bridge_gate.py').read().split('rows=[];allop')[0]   # reuse helper defs only
ns={}; exec(src,ns)
compare=ns['compare']; man=ns['man']; tr=ns['tr']
OUT='/workspace/tg/bridge100'
per=pd.read_csv(f'{OUT}/bridge_gate_per_isolate.csv')
# 1. the 5 target-gene misses
misses=[]
for r in per.itertuples():
    for x in str(r.cryptic_only).split('|'):
        if x and x!='nan' and x.split('@')[0] in G.TARGET: misses.append((r.sample_id,x))
g=lambda s: json.load(open(f'{OUT}/{s}/genotype.json'))
print('TARGET MISSES',len(misses))
for s,x in misses: print(' ',s,x,'breadth',g(s)['genome_breadth_pct'],'gmed',g(s)['genome_median_depth'])
# 2. refilter at FRS>=0.75, alt reads>=5 (and baseline 0.9 for reference)
def calls(s,frs,alt):
    a,i,_=G.read_vcf(f'{OUT}/{s}/regions_all.vcf.gz',min_frs=frs,min_alt=alt)
    b,j,_=G.read_vcf(f'{OUT}/{s}/genome_sites.vcf.gz',min_frs=frs,min_alt=alt)
    t={x for x in G.gene_mutations(a,i,G.TARGET)}; p={x for x in G.gene_mutations(b,j,G.PANEL,promoters=False)}
    return t|p
res={}
for frs,alt in [(0.9,0),(0.75,5)]:
    M=O=C=TM=TO=TC=0; nulls=0; detail=[]
    for r in man.itertuples():
        c=tr[tr.UNIQUEID==r.UNIQUEID]
        bad=c[c.IS_NULL|c.IS_MINOR]; badk={(x.GENE,re.sub(r'[A-Za-z!]$','',x.MUTATION)) for x in bad.itertuples()}
        ours=calls(r.sample_id,frs,alt)
        keep={x for x in ours if (x[0],re.sub(r'[A-Za-z!]$','',x[1])) not in badk}; nulls+=len(ours)-len(keep)
        cc=c[~c.IS_NULL&~c.IS_MINOR&~c.MUTATION.str.startswith('del_')&~(c.INDEL_LENGTH<=-50)]
        cc=cc[cc.GENE.isin(G.TARGET)|(cc.GENE.isin(G.PANEL)&(cc.GENE_POSITION>0))]
        th={(a,b) for a,b in zip(cc.GENE,cc.MUTATION)}
        keep={x for x in keep if not (x[0]=='ethA' and '_del_' in x[1] and len(x[1].split('_')[2])>=50)}
        m,op,cp=compare(keep,th); tm,top,tcp=compare({x for x in keep if x[0] in G.TARGET},{x for x in th if x[0] in G.TARGET})
        M+=m;O+=len(op);C+=len(cp);TM+=tm;TO+=len(top);TC+=len(tcp)
        detail.append(dict(sample_id=r.sample_id,ours_only=op,cryptic_only=cp,on_null_minor=sorted(ours-keep)))
    res[(frs,alt)]=dict(matched=M,ours_only=O,cryptic_only=C,conc=round(M/(M+O+C),5),t_matched=TM,t_ours_only=TO,t_cryptic_only=TC,t_conc=round(TM/(TM+TO+TC),5),our_calls_on_cryptic_null_or_minor=nulls,detail=detail)
    print(f'FRS>={frs} alt>={alt}: all {M}/{M+O+C}={M/(M+O+C):.5f} (ours-only {O}, cryptic-only {C}); 5-gene {TM}/{TM+TO+TC}={TM/(TM+TO+TC):.5f} (ours-only {TO}, cryptic-only {TC}); our calls on CRyPTIC null/minor positions {nulls}')
b=res[(0.9,0)]; n=res[(0.75,5)]
bd={d['sample_id']:d for d in b['detail']}
print('NEW TRUE POSITIVES (cryptic-only at 0.9 now matched):')
for d in n['detail']:
    gone=set(map(tuple,bd[d['sample_id']]['cryptic_only']))-set(map(tuple,d['cryptic_only']))
    if gone: print(' ',d['sample_id'],sorted('@'.join(x) for x in gone))
print('NEW OURS-ONLY (potential FP vs CRyPTIC):')
for d in n['detail']:
    new=set(map(tuple,d['ours_only']))-set(map(tuple,bd[d['sample_id']]['ours_only']))
    if new: print(' ',d['sample_id'],sorted('@'.join(x) for x in new))
print('NEW CALLS ON CRyPTIC NULL/MINOR POSITIONS (excluded from comparison):')
for d in n['detail']:
    new=set(map(tuple,d['on_null_minor']))-set(map(tuple,bd[d['sample_id']]['on_null_minor']))
    if new: print(' ',d['sample_id'],sorted('@'.join(x) for x in new))
json.dump({f'{k[0]}_{k[1]}':{kk:vv for kk,vv in v.items() if kk!='detail'} for k,v in res.items()},open('/workspace/tg/prod/audit_a46_refilter.json','w'),indent=1)
