# v8_dev D3 (Addendum E): mechanism diagnostic, pan-genome + SNP scan. No predictor is built. Exploratory.
import pandas as pd, numpy as np, json, gzip
B='/workspace/lineageguard/al_redesign'; V=f'{B}/v7'
X=pd.read_csv(f'{V}/loco/data/X_eval2259.csv.gz',index_col=0,dtype={0:str}); X.index=X.index.astype(str)
L=pd.read_csv(f'{V}/loco/data/mic_intervals_eval2259.csv',dtype={'genome_id':str}); C=pd.read_csv(f'{V}/loco/data/clusters.csv',dtype={'genome_id':str}).set_index('genome_id').cluster
def has(pat):
    c=[k for k in X.columns if any(k.startswith(p) for p in pat)]; return X[c].sum(axis=1)>0
G=pd.DataFrame(index=X.index)
G['aac6Ib']=has(["aac(6')-Ib"]); G['ant2Ia']=has(["ant(2'')-Ia"]); G['aac3II']=has(['aac(3)-II']); G['aac3other']=has(['aac(3)-I','aac(3)-IV','aac(3)-VI'])&~G.aac3II
G['methylase']=has(['armA','rmt','npm']); G['aph2']=has(["aph(2'')"])
aacc=[k for k in X.columns if k.startswith("aac(6')-Ib")]; G['hits']=(X[aacc]>0).sum(axis=1)
other=G[['ant2Ia','aac3II','aac3other','methylase','aph2']].any(axis=1)
G['ameneg']=~(G[['aac6Ib']].any(axis=1)|other); G['single']=(G.hits==1)&~other; G['single_b']=G.hits==1
a=L[L.drug=='amikacin'].copy(); a['cluster']=C.reindex(a.genome_id).values
a['y']=np.where(a.lo>=3.0,1,np.where(a.hi<=3.0,0,np.nan)); a=a[a.y.notna()].set_index('genome_id')
a=a.join(G); a['c12']=a.cluster==12
sets={}
for name,col in [('ameneg','ameneg'),('single','single'),('single_b','single_b')]:
    s=a[a[col]]
    sets[name]=dict(A=s[s.c12&(s.y==1)].index, B=s[~s.c12&(s.y==0)].index, c12S=s[s.c12&(s.y==0)].index, trR=s[~s.c12&(s.y==1)].index)
counts={k:{g:len(v) for g,v in d.items()} for k,d in sets.items()}; print('counts',counts)
allc12=a[a.c12].index; alltr=a[~a.c12].index
need=sorted(set().union(*[set(x) for d in sets.values() for x in d.values()])|set(allc12)|set(alltr))
# pan-genome
R=pd.read_csv(f'{B}/data/mendeley_kp/gene_presence_absence.Rtab.gz',sep='\t',index_col=0,usecols=lambda c: c=='Gene' or c in set(need))
pan=(R.T>0).astype(np.int8); print('pan',pan.shape)
ann=pd.read_csv(f'{B}/data/mendeley_kp/gene_presence_absence_name_to_anno.tsv',sep=',' ,index_col=0).iloc[:,-1] if True else None
# SNP from VCF
cols=None; mats=[]; ids=[]
with gzip.open(f'{B}/data/mendeley_kp/Klebsiella_pneumoniae.vcf.gz','rt') as f:
    for line in f:
        if line.startswith('#CHROM'): hdr=line.rstrip('\n').split('\t'); break
keep=[i for i,h in enumerate(hdr) if h in set(need)]; kn=[hdr[i] for i in keep]
for ch in pd.read_csv(f'{B}/data/mendeley_kp/Klebsiella_pneumoniae.vcf.gz',sep='\t',comment=None,skiprows=lambda i: False,header=None,
                      names=hdr,usecols=[0,1,4]+keep,dtype=str,chunksize=20000,
                      skipinitialspace=False,on_bad_lines='skip',engine='c') if False else []:
    pass
rows=[]
import itertools
with gzip.open(f'{B}/data/mendeley_kp/Klebsiella_pneumoniae.vcf.gz','rt') as f:
    for line in f:
        if line[0]=='#': continue
        p=line.rstrip('\n').split('\t'); alts=p[4].split(',')
        bad={str(i+1) for i,x in enumerate(alts) if x=='*'}
        g=np.array([p[i] for i in keep]); v=~np.isin(g,['0','.'])&~np.isin(g,list(bad))
        if v.any(): rows.append((f'{p[0]}:{p[1]}',np.packbits(v)))
snp=pd.DataFrame(np.unpackbits(np.stack([r[1] for r in rows]),axis=1)[:,:len(kn)].T,index=kn,columns=[r[0] for r in rows]).astype(np.int8)
print('snp',snp.shape)
rng=np.random.default_rng(20261203); out={'counts':counts}
def scan(M,name,setname,annot=None):
    d=sets[setname]; A=[g for g in d['A'] if g in M.index]; Bb=[g for g in d['B'] if g in M.index]
    fa=M.loc[A].mean(); keepf=fa[fa>=0.2].index; Z=M.loc[A+Bb,keepf].values.astype(np.float32)
    lab=np.r_[np.ones(len(A)),np.zeros(len(Bb))]
    def dd(l): return Z[l==1].mean(0)-Z[l==0].mean(0)
    obs=dd(lab); mx=[np.abs(dd(rng.permutation(lab))).max() for _ in range(1000)]; thr=float(np.quantile(mx,0.95))
    res=pd.DataFrame({'d':obs,'fA':Z[lab==1].mean(0),'fB':Z[lab==0].mean(0)},index=keepf)
    for k in ['c12S','trR']:
        ix=[g for g in d[k] if g in M.index]; res['f_'+k]=M.loc[ix,keepf].mean().values if ix else np.nan
    res['f_allc12']=M.loc[[g for g in allc12 if g in M.index],keepf].mean().values; res['f_alltr']=M.loc[[g for g in alltr if g in M.index],keepf].mean().values
    res['sep']=res.d.abs()>thr
    res['within_c12']=(res.f_c12S-res.fA)<=-0.2; res['within_tr']=(res.f_trR-res.fB)>=0.2
    res['candidate']=res.sep&(res.d>0)&(res.within_c12|res.within_tr)
    if annot is not None: res['anno']=annot.reindex(res.index).values
    top=res.sort_values('d',ascending=False).head(10)
    out[f'{name}/{setname}']=dict(nA=len(A),nB=len(Bb),n_features_tested=len(keepf),perm_thr_maxabs_d=round(thr,3),n_sep_pos=int((res.sep&(res.d>0)).sum()),
        n_candidate=int(res.candidate.sum()),top10=top.round(3).reset_index().to_dict('records'),
        candidates=res[res.candidate].sort_values('d',ascending=False).head(15).round(3).reset_index().to_dict('records'))
    res.to_csv(f'{V}/v8_dev/d3_{name}_{setname}.csv')
for s in sets:
    scan(pan,'pan',s,ann); scan(snp,'snp',s)
# batch / study check
md=pd.read_csv(f'{B}/data/mendeley_kp/metadata_checkm.csv',sep='\t',dtype={'genome_id':str},usecols=['genome_id','antibiotic','laboratory_typing_method','laboratory_typing_platform','vendor','testing_standard','testing_standard_year','source','ST'])
md=md[md.antibiotic.str.lower()=='amikacin'].drop_duplicates('genome_id').set_index('genome_id')
bt={}
for s in sets:
    d=sets[s]
    for gname in ['A','B','c12S','trR']:
        m=md.reindex(d[gname])
        bt[f'{s}/{gname}']={c:m[c].fillna('NA').astype(str).value_counts().head(5).to_dict() for c in ['laboratory_typing_method','laboratory_typing_platform','vendor','testing_standard','testing_standard_year','source','ST']}
out['batch']=bt
json.dump(out,open(f'{V}/v8_dev/d3_mechanism_scan.json','w'),indent=1,default=str)
for k,v in out.items():
    if k in('batch','counts'): continue
    print(k,{x:v[x] for x in ['nA','nB','n_features_tested','perm_thr_maxabs_d','n_sep_pos','n_candidate']})
