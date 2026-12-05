import pandas as pd,json,subprocess,time
a=pd.read_csv('ext_accessions.csv',dtype=str)
bs=[x for x in a.biosample.dropna().unique() if x.startswith('SAM')]
E='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'
def cj(url,data=None):
    cmd=['curl','-s',url]+(['--data',data] if data else [])
    for i in range(4):
        r=subprocess.run(cmd,capture_output=True,text=True).stdout
        try: return json.loads(r)
        except: time.sleep(2)
    raise SystemExit('fail '+url)
ids=[]
for i in range(0,len(bs),150):
    term=' OR '.join(f'{x}[BioSample]' for x in bs[i:i+150])
    j=cj(E+'esearch.fcgi',f'db=assembly&retmode=json&retmax=1000&term={term}');ids+=j['esearchresult']['idlist'];time.sleep(0.4)
print('assembly uids',len(ids))
rows=[]
for i in range(0,len(ids),200):
    j=cj(E+'esummary.fcgi','db=assembly&retmode=json&id='+','.join(ids[i:i+200]))['result']
    for u in j.get('uids',[]):
        r=j[u];rows.append(dict(uid=u,acc=r.get('assemblyaccession'),biosample=r.get('biosampleaccn'),status=r.get('assemblystatus'),
           contign50=r.get('contign50'),ftp=r.get('ftppath_genbank'),submitter=r.get('submitterorganization'),
           seqreleasedate=r.get('seqreleasedate'),coverage=r.get('coverage')))
    time.sleep(0.4)
d=pd.DataFrame(rows);d.to_csv('ncbi_assemblies.csv',index=False)
m=a.merge(d[['biosample','acc','status']].drop_duplicates('biosample'),on='biosample',how='left')
print(m.groupby('cohort').apply(lambda g: f"{g.acc.notna().sum()}/{len(g)}").to_string())
print(d.status.value_counts().to_dict())
