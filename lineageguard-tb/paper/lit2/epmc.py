import json,sys,urllib.request,urllib.parse
q=sys.argv[1]; n=int(sys.argv[2]) if len(sys.argv)>2 else 15
url="https://www.ebi.ac.uk/europepmc/webservices/rest/search?"+urllib.parse.urlencode(dict(query=q,format="json",pageSize=n,resultType="lite",sort="CITED desc" if len(sys.argv)>3 else ""))
d=json.load(urllib.request.urlopen(url,timeout=40))
print("#",q,"| hits:",d.get("hitCount"),"|",url)
for r in d["resultList"]["result"]:
    print(f"- {r.get('pubYear')} | {r.get('title')} | {r.get('authorString','')[:80]} | {r.get('journalTitle','')} | doi:{r.get('doi','')} | src:{r.get('source')}")
