# Builds ext_accessions.csv: accession + cohort only. Phenotype columns are used ONLY to keep binary-labelled rows
# (R or S; drops I/missing) -- the same membership rule that defined the known 1,046 set. Phenotype is never printed or written.
import pandas as pd, glob
E='/workspace/lineageguard/postg_sources/ext/'
n=pd.read_csv(E+'ncbi_eth_table.csv')
n=n[n.eth.isin(['resistant','susceptible'])&(~n.inC.astype(bool))]
ena=pd.concat([pd.read_csv(f,sep='\t').assign(proj=int(f.split('PRJNA')[1].split('.')[0])) for f in glob.glob(E+'ena_PRJNA*.tsv')])
il=ena[(ena.instrument_platform=='ILLUMINA')&(ena.library_strategy=='WGS')]
rows=[]
names={1087582:'FIND_XDR',1160005:'SeqTreat',1260069:'Mexico',957554:'Israel'}
for _,r in n.iterrows():
    p=int(r.proj) if str(r.proj).isdigit() else None
    if p not in names: continue
    runs=il[il.sample_accession==r.acc]
    if len(runs)==0: continue
    rows.append(dict(cohort=names[p],biosample=r.acc,genome_id='',runs=';'.join(runs.run_accession),
        read_count=int(runs.read_count.sum()),base_count=int(runs.base_count.sum()),
        fastq_bytes=int(sum(sum(int(x) for x in str(b).split(';')) for b in runs.fastq_bytes))))
b=pd.read_csv(E+'bvbrc_binary_nonCRyPTIC.csv',dtype={'genome_id':str})
b=b[b.resistant_phenotype.isin(['Resistant','Susceptible'])]
for _,r in b.iterrows():
    rows.append(dict(cohort='BVBRC_indep',biosample=r.biosample_accession if isinstance(r.biosample_accession,str) else '',
        genome_id=r.genome_id,runs=r.sra_accession,read_count=None,base_count=None,fastq_bytes=None))
out=pd.DataFrame(rows); out.to_csv('ext_accessions.csv',index=False)
print(out.cohort.value_counts().to_string()); print('total',len(out))
