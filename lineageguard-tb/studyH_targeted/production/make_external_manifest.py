# Builds the accession-only external manifest. Reads ONLY accession/cohort/size columns of ext_accessions.csv
# (which itself contains no phenotype column) and the genome-id fix table. No phenotype/label file is opened.
import pandas as pd
a=pd.read_csv('/workspace/tg/work/ext_accessions.csv',dtype=str,usecols=['cohort','biosample','genome_id','runs'])
fix=pd.read_csv('/workspace/tg/work/bvbrc_assembly_status.csv',dtype=str,usecols=['genome_id','gid'])
bv=pd.read_csv('/workspace/tg/work/bvbrc_ena.tsv',sep='\t',header=None,dtype=str,usecols=[0,1,2,3,4,8],names=['gid0','acc','run','plat','strat','l','rc','bc','fb'])
rows=[]
for r in a.itertuples():
    if r.cohort!='BVBRC_indep':
        rows.append(dict(sample_id=r.biosample,kind='reads',runs=r.runs,genome_id='',cohort=r.cohort)); continue
    gid=fix[fix.genome_id==r.genome_id].gid.iloc[0]
    e=bv[(bv.gid0==r.genome_id)&(bv.plat=='ILLUMINA')&(bv.strat=='WGS')]
    has_fq=len(e)>0 and e.fb.fillna('').str.len().gt(0).any()
    if len(e)==0: continue   # the 1 BV-BRC record with no Illumina WGS run is outside the 1,046 set (plan section 4)
    sid=gid if not has_fq else (r.biosample if isinstance(r.biosample,str) else gid)  # assembly-only isolates keyed by BV-BRC genome_id (text)
    rows.append(dict(sample_id=sid,kind='reads' if has_fq else 'assembly',runs=';'.join(e.run) if has_fq else '',genome_id=gid,cohort='BVBRC_indep'))
m=pd.DataFrame(rows)
assert m.sample_id.is_unique
m.to_csv('/workspace/tg/prod/external_manifest.csv',index=False)
print(m.groupby(['cohort','kind']).size().to_string()); print('total',len(m))
