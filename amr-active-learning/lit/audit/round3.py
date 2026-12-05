import json,urllib.parse,urllib.request,re,time
UA={"User-Agent":"LineageGuard-lit-audit/1.0"}
def get(u): return urllib.request.urlopen(urllib.request.Request(u,headers=UA),timeout=60).read().decode()
out={}
AX={"C7":'abs:"active learning" AND abs:confound*',"C8":'abs:"active learning" AND abs:"causal effect"',"C9":'abs:"experimental design" AND abs:phylogen*',
"C10":'abs:"active learning" AND abs:"population structure"',"C11":'abs:"active learning" AND abs:counterfactual AND abs:pairs',"C12":'abs:"batch active learning" AND abs:"log-determinant"',
"T1e":'abs:"active learning" AND (abs:bacterial OR abs:bacteria) AND abs:genome'}
for k,q in AX.items():
    x=get("https://export.arxiv.org/api/query?"+urllib.parse.urlencode(dict(search_query=q,max_results=25)))
    n=int(re.search(r"<opensearch:totalResults[^>]*>(\d+)",x).group(1))
    ents=re.findall(r"<entry>(.*?)</entry>",x,re.S)
    out["arxiv:"+k]=dict(query=q,n=n,top=[(re.sub(r"\s+"," ",re.search(r"<title>(.*?)</title>",e,re.S).group(1)),re.search(r"<published>(\d{4})",e).group(1),re.search(r"<id>(.*?)</id>",e).group(1)) for e in ents])
    time.sleep(3.5)
EP={"C7":'(ABSTRACT:"active learning") AND (ABSTRACT:confound* OR ABSTRACT:"population structure" OR ABSTRACT:"lineage effect*")',
"C9":'(ABSTRACT:"experimental design" OR ABSTRACT:"optimal design") AND ABSTRACT:phylogen* AND (ABSTRACT:phenotyp* OR ABSTRACT:trait*) AND (ABSTRACT:select* OR ABSTRACT:sampling)',
"C13":'(ABSTRACT:"phylogenetically independent contrasts" OR ABSTRACT:"pairwise comparisons" OR ABSTRACT:"sister pairs" OR ABSTRACT:"matched pairs") AND (ABSTRACT:"antimicrobial resistance" OR ABSTRACT:"drug resistance") AND (ABSTRACT:genom*)'}
for k,q in EP.items():
    d=json.loads(get("https://www.ebi.ac.uk/europepmc/webservices/rest/search?"+urllib.parse.urlencode(dict(query=q,format="json",pageSize=25))))
    out["epmc:"+k]=dict(query=q,n=d["hitCount"],top=[(r.get("title"),r.get("pubYear"),r.get("doi") or r.get("id")) for r in d["resultList"]["result"]])
json.dump(out,open("res_round3.json","w"),indent=1)
for k,v in out.items():
    print("==",k,v["n"])
    for t in v["top"]: print("  -",str(t[0])[:105],"|",t[1],"|",t[2])
