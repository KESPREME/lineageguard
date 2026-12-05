import sys,json,urllib.parse,urllib.request
q=sys.argv[1]; n=int(sys.argv[2]) if len(sys.argv)>2 else 6; L=int(sys.argv[3]) if len(sys.argv)>3 else 1500
u="https://www.ebi.ac.uk/europepmc/webservices/rest/search?"+urllib.parse.urlencode(dict(query=q,format="json",resultType="core",pageSize=n))
d=json.load(urllib.request.urlopen(u,timeout=60))
print("HITS",d.get("hitCount"))
for r in d['resultList']['result']:
  print('##',r.get('title'),'|',r.get('authorString','')[:150],'|',r.get('journalInfo',{}).get('journal',{}).get('title') or r.get('bookOrReportDetails',{}).get('publisher') or r.get('source'),r.get('firstPublicationDate'),'|doi',r.get('doi'),'|pmid',r.get('pmid'))
  print((r.get('abstractText') or '')[:L].replace('\n',' '));print()
