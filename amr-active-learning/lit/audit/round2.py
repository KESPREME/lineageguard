import json,urllib.parse,urllib.request,time,re
UA={"User-Agent":"LineageGuard-lit-audit/1.0"}
def get(u):
    return json.loads(urllib.request.urlopen(urllib.request.Request(u,headers=UA),timeout=60).read())
out={}
PM=[("R2a",'("adaptive design"[tiab] OR "experimental design"[tiab] OR "adaptive sampling"[tiab] OR "sequential design"[tiab]) AND (GWAS[tiab] OR "genome-wide association"[tiab]) AND (bacteri*[tiab] OR microb*[tiab])'),
("R2b",'("which isolates"[tiab] OR "isolate selection"[tiab] OR "selecting isolates"[tiab]) AND (phenotyp*[tiab]) AND (sequenc*[tiab])'),
("R2c",'("expected information gain"[tiab] OR "information gain"[tiab] OR "Bayesian optimal design"[tiab]) AND (genotyp*[tiab]) AND (phenotyp*[tiab])'),
("R2d",'("active learning"[tiab] OR "adaptive sampling"[tiab]) AND ("antimicrobial resistance"[tiab] OR "antibiotic resistance"[tiab])'),
("R2e",'("training set"[tiab] OR "training population"[tiab]) AND (optimi*[tiab]) AND (bacteri*[tiab] OR pathogen*[tiab] OR antimicrob*[tiab])')]
EP=[("R2a",'(ABSTRACT:"adaptive design" OR ABSTRACT:"experimental design" OR ABSTRACT:"adaptive sampling") AND (ABSTRACT:GWAS OR ABSTRACT:"genome-wide association") AND (ABSTRACT:bacteri* OR ABSTRACT:microb*)'),
("R2d",'(ABSTRACT:"active learning" OR ABSTRACT:"adaptive sampling" OR ABSTRACT:"adaptive experimental design") AND (ABSTRACT:"antimicrobial resistance" OR ABSTRACT:"antibiotic resistance")'),
("R2f",'(ABSTRACT:"active learning") AND (ABSTRACT:"antimicrobial resistance" OR ABSTRACT:"antibiotic resistance" OR ABSTRACT:"resistance prediction")')]
for q,t in PM:
    d=get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?"+urllib.parse.urlencode(dict(db="pubmed",term=t,retmode="json",retmax=20)))["esearchresult"]
    ids=d["idlist"]; tops=[]
    if ids:
        time.sleep(.5); s=get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?"+urllib.parse.urlencode(dict(db="pubmed",id=",".join(ids),retmode="json")))["result"]
        tops=[(s[i]["title"],s[i]["pubdate"][:4],"PMID"+i) for i in ids]
    out["pubmed:"+q]=dict(query=t,n=int(d["count"]),top=tops); time.sleep(.5)
for q,t in EP:
    d=get("https://www.ebi.ac.uk/europepmc/webservices/rest/search?"+urllib.parse.urlencode(dict(query=t,format="json",pageSize=25)))
    out["epmc:"+q]=dict(query=t,n=d["hitCount"],top=[(r.get("title"),r.get("pubYear"),r.get("doi") or r.get("id"),r.get("source")) for r in d["resultList"]["result"]])
for q,t in [("R2a","bayesian adaptive experimental design bacterial GWAS phenotyping isolates"),("R2d","active learning antimicrobial resistance prediction genomes"),("R2g","sibling pair design phylogenetically matched isolates resistance mutation")]:
    d=get("https://api.openalex.org/works?"+urllib.parse.urlencode(dict(search=t,per_page=20)))
    out["openalex:"+q]=dict(query=t,n=d["meta"]["count"],top=[(r["title"],r["publication_year"],r.get("doi") or r["id"]) for r in d["results"]])
# forward citations
for name,doi in [("cites_Yu2025","10.1371/journal.pbio.3003539"),("cites_Yu2025_preprint","10.1101/2025.01.07.631773"),("cites_BASSGWAS","10.64898/2026.08.26.747358"),("cites_PARNAS","10.1093/sysbio/syad028")]:
    try:
        w=get("https://api.openalex.org/works/doi:"+doi); wid=w["id"].split("/")[-1]
        d=get("https://api.openalex.org/works?"+urllib.parse.urlencode({"filter":"cites:"+wid,"per_page":100}))
        out["openalex:"+name]=dict(query="filter=cites:"+wid,n=d["meta"]["count"],top=[(r["title"],r["publication_year"],r.get("doi") or r["id"]) for r in d["results"]])
    except Exception as e: out["openalex:"+name]=dict(query=doi,n=None,err=str(e),top=[])
json.dump(out,open("res_round2.json","w"),indent=1)
for k,v in out.items():
    print("==",k,v["n"],v.get("err",""))
    for t in v["top"]: print("  -",str(t[0])[:120],"|",t[1],"|",t[2])
