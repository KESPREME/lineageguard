import pandas as pd,subprocess,io
F='run_accession,fastq_bytes,base_count,read_count'
def q(acc):
    o=subprocess.run(['curl','-sf','--max-time','120',f'https://www.ebi.ac.uk/ena/portal/api/filereport?accession={acc}&result=read_run&fields={F}&format=tsv&limit=0'],capture_output=True,text=True).stdout
    return pd.read_csv(io.StringIO(o),sep='\t',dtype=str) if o.strip() else pd.DataFrame()
m=pd.read_csv('external_manifest.csv',dtype=str); runs=sorted(set(r for x in m.runs.dropna() for r in x.split(';') if r))
fm=pd.read_csv('external_ena_format.csv',dtype=str)
ext=pd.read_csv('external_ena_sizes.csv',dtype=str)  # cached ENA metadata (fetched by the first run of this script)
ext=ext.reset_index(drop=True); ext.to_csv('external_ena_sizes.csv',index=False)
G=4411532
def capped(r):
    fb=[int(x) for x in str(r.fastq_bytes).split(';') if x]; fb=[b for b in fb][-2:] if len(fb)>2 else fb
    full=sum(fb); bc=max(1,int(r.base_count or 1)); f=min(1,60*G/bc)
    return pd.Series(dict(full=full,capped=sum(min(b,b*f*1.06+2e6) for b in fb),depth=bc/G))
e=ext.join(ext.apply(capped,axis=1)).merge(m.assign(runs=m.runs.str.split(';')).explode('runs')[['runs','cohort']].rename(columns={'runs':'run_accession'}),on='run_accession')
print('runs',len(e),'full GB',round(e.full.sum()/1e9,1),'capped GB',round(e.capped.sum()/1e9,1),'runs with depth<60x (capped=whole)',int((e.depth<60).sum()),'depth<30x',int((e.depth<30).sum()))
print(e.groupby('cohort').agg(n=('full','size'),full_GB=('full',lambda x:round(x.sum()/1e9,1)),capped_GB=('capped',lambda x:round(x.sum()/1e9,1)),full_median_MB=('full',lambda x:round(x.median()/1e6)),depth_median=('depth','median')).to_string())
e.to_csv('external_size_estimate_per_run.csv',index=False)
# scenarios: share s of runs need a full file instead of / in addition to the capped download
gain=(e.full-e.capped).clip(lower=0); mean_extra=gain.mean(); mean_full=e.full.mean()
for lab,po,pr in [('bridge-1 rates: ordered 3%, capped-QC retry 3%',0.03,0.03),('upper: ordered 8.5%, retry 6%',0.085,0.06),('stress: ordered 20%, retry 6%',0.20,0.06)]:
    n=len(e); extra=n*po*mean_extra + n*pr*mean_full   # ordered: whole instead of capped; retry: capped wasted + whole
    print(lab,'total GB',round((e.capped.sum()+extra)/1e9,1),'extra GB',round(extra/1e9,1))
print('mean full MB',round(mean_full/1e6),'mean capped MB',round(e.capped.mean()/1e6))
