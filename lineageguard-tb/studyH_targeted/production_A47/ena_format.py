import pandas as pd,subprocess,io,sys
F='run_accession,submitted_format,submitted_ftp,instrument_model,first_public,center_name'
def q(acc):
    o=subprocess.run(['curl','-sf','--max-time','120',f'https://www.ebi.ac.uk/ena/portal/api/filereport?accession={acc}&result=read_run&fields={F}&format=tsv&limit=0'],capture_output=True,text=True).stdout
    return pd.read_csv(io.StringIO(o),sep='\t',dtype=str) if o.strip() else pd.DataFrame()
b=pd.read_csv('bridge_manifest.csv'); rows=[q(r) for r in b.runs]
bf=pd.concat(rows); bf['ordered']=bf.run_accession.isin(['ERR2184288','ERR2184543','ERR2510676'])
bf.to_csv('bridge100_ena_format.csv',index=False)
print(bf.groupby(['submitted_format','ordered']).size().to_string())
print(bf[bf.ordered][['run_accession','submitted_format','instrument_model','center_name','first_public']].to_string())
m=pd.read_csv('external_manifest.csv',dtype=str); runs=set(r for x in m.runs.dropna() for r in x.split(';') if r)
ext=pd.concat([q(p) for p in ['PRJNA1087582','PRJNA1160005','PRJNA1260069','PRJNA957554']])
bv=[q(r) for r in sorted(runs) if r.startswith(('ERR','SRR','DRR')) and r not in set(ext.run_accession)]
ext=pd.concat([ext]+bv); ext=ext[ext.run_accession.isin(runs)]
ext.to_csv('external_ena_format.csv',index=False)
print('external runs in manifest',len(runs),'with format info',len(ext)); print(ext.submitted_format.fillna('NA').value_counts().to_string())
