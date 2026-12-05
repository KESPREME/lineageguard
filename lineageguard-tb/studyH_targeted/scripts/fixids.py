import pandas as pd,json,subprocess
m=pd.read_csv('bvbrc_assembly_status.csv',dtype=str)
bad=m[m.acc_match=='False']
fixed={}
for _,r in bad.iterrows():
    q=[f"eq(sra_accession,{x})" for x in str(r.runs).split(',')]+([f"eq(biosample_accession,{r.biosample})"] if isinstance(r.biosample,str) else [])
    url="https://www.bv-brc.org/api/genome/?or("+",".join(q)+")&select(genome_id,genome_status,sra_accession,biosample_accession,contigs,genome_length,contig_n50,assembly_accession)"
    j=json.loads(subprocess.run(['curl','-s','-H','Accept: application/json',url],capture_output=True,text=True).stdout)
    fixed[r.gid]=j
    print(r.gid,r.runs,[(x['genome_id'],x.get('sra_accession'),x.get('genome_status'),x.get('contigs'),x.get('genome_length')) for x in j])
json.dump(fixed,open('bvbrc_fixed.json','w'))
