import json,urllib.request,urllib.parse,time,re
exec(open('xref.py').read().split('import time')[0].replace('import json,urllib.request,urllib.parse,sys',''))
for q in qs:
    time.sleep(1)
    t=re.sub(r'[^\w\s-]',' ',q)
    u='https://www.ebi.ac.uk/europepmc/webservices/rest/search?format=json&pageSize=2&resultType=lite&query='+urllib.parse.quote(f'TITLE:"{t}"' if len(q.split())<14 or True else t)
    try:
        r=json.load(urllib.request.urlopen(u,timeout=30))['resultList']['result']
        if not r:
            u='https://www.ebi.ac.uk/europepmc/webservices/rest/search?format=json&pageSize=2&resultType=lite&query='+urllib.parse.quote(t)
            r=json.load(urllib.request.urlopen(u,timeout=30))['resultList']['result']
        it=r[0] if r else {}
        print('Q:',q[:60],'\n  ->',it.get('doi'),'|',it.get('title','')[:110],'|',it.get('journalTitle'),'|',it.get('pubYear'),'|',it.get('authorString','')[:60],'| PMID',it.get('pmid'))
    except Exception as e: print('ERR',q[:50],e)
