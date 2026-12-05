# Descriptive stats for RESEARCH_v7. Label-free stats use all genomes.
# Label-derived stats use ONLY Yu-deposit 'training'/'val' audit rows (never v6 held-out clades / T').
import pandas as pd, glob, os, collections, json
out={}
tsv=glob.glob('pilot_v51/amrfinder/tsv/*')
rows=[]
for f in tsv:
    sp=os.path.basename(f).split('_')[0]
    try: d=pd.read_csv(f,sep='\t',dtype=str)
    except Exception as e: continue
    d['sp']=sp; d['gid']=os.path.basename(f).split('_',1)[1].rsplit('.',1)[0] if '_' in os.path.basename(f) else ''
    rows.append(d)
A=pd.concat(rows)
out['n_files']=collections.Counter(os.path.basename(f).split('_')[0] for f in tsv)
out['method_counts']={sp:A[A.sp==sp]['Method'].value_counts().to_dict() for sp in ['kp','sa']}
out['type_counts']={sp:A[A.sp==sp]['Type'].value_counts().to_dict() for sp in ['kp','sa']}
P=A[A.Method.isin(['POINTX','POINTN','POINTP'])]
out['top_point']={sp:P[P.sp==sp]['Element symbol'].value_counts().head(25).to_dict() for sp in ['kp','sa']}
kp=A[A.sp=='kp']
omp=kp[kp['Element symbol'].str.contains('omp',case=False,na=False)]
out['kp_omp_elements']=omp['Element symbol'].value_counts().head(30).to_dict()
out['kp_genomes_any_omp_point']=int(omp.gid.nunique())
bl=kp[(kp.Class=='BETA-LACTAM')]
out['kp_betalactam_subclass']=bl['Subclass'].value_counts().to_dict()
out['kp_genomes_with_carbapenemase']=int(bl[bl.Subclass=='CARBAPENEM'].gid.nunique())
out['kp_genomes_total_annotated']=int(kp.gid.nunique())
json.dump(out,open('v7/desc_stats_labelfree.json','w'),indent=1,default=str)
print(json.dumps(out,indent=1,default=str)[:6000])
