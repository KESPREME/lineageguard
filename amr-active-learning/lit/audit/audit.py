import json,sys,time,urllib.parse,urllib.request,re,datetime
UA={"User-Agent":"LineageGuard-lit-audit/1.0 (mailto:research-audit@example.invalid)"}
def get(u,tries=3):
    for k in range(tries):
        try:
            req=urllib.request.Request(u,headers=UA)
            return urllib.request.urlopen(req,timeout=60).read().decode('utf-8','replace')
        except Exception as e:
            err=str(e); time.sleep(3*(k+1))
    raise RuntimeError(err)
# id, theme, keyword string (for crossref/s2/openalex/arxiv), pubmed/epmc boolean
Q=[
("T1a","T1","active learning antimicrobial resistance genome prediction",
 '"active learning"[tiab] AND (antimicrobial[tiab] OR antibiotic[tiab] OR "drug resistance"[tiab]) AND (genom*[tiab] OR sequencing[tiab])',
 '(TITLE:"active learning" OR ABSTRACT:"active learning") AND (ABSTRACT:antimicrobial OR ABSTRACT:antibiotic OR ABSTRACT:"drug resistance") AND (ABSTRACT:genom* OR ABSTRACT:sequencing)'),
("T1b","T1","active learning antimicrobial susceptibility testing whole genome sequencing",
 '"active learning"[tiab] AND ("susceptibility testing"[tiab] OR "phenotypic testing"[tiab] OR "AST"[tiab])',
 '(TITLE:"active learning" OR ABSTRACT:"active learning") AND (ABSTRACT:"susceptibility testing" OR ABSTRACT:"phenotypic testing")'),
("T1c","T1","active learning tuberculosis drug resistance mutations",
 '"active learning"[tiab] AND (tuberculosis[tiab] OR mycobacter*[tiab])',
 '(TITLE:"active learning" OR ABSTRACT:"active learning") AND (ABSTRACT:tuberculosis OR ABSTRACT:mycobacter*)'),
("T1d","T1","active learning genotype phenotype pathogen label acquisition",
 '"active learning"[tiab] AND (genotype[tiab] OR genotypic[tiab]) AND (phenotype[tiab] OR phenotypic[tiab]) AND (bacteri*[tiab] OR virus[tiab] OR viral[tiab] OR pathogen*[tiab])',
 '(TITLE:"active learning" OR ABSTRACT:"active learning") AND (ABSTRACT:genotyp*) AND (ABSTRACT:phenotyp*) AND (ABSTRACT:bacteri* OR ABSTRACT:viral OR ABSTRACT:pathogen*)'),
("T2a","T2","phylogeny-aware active learning batch selection",
 '"active learning"[tiab] AND (phylogen*[tiab] OR clade*[tiab] OR lineage*[tiab])',
 '(TITLE:"active learning" OR ABSTRACT:"active learning") AND (ABSTRACT:phylogen* OR ABSTRACT:clade* OR ABSTRACT:lineage*)'),
("T2b","T2","phylogenetic diversity selection isolates for phenotyping",
 '(phylogen*[tiab]) AND ("representative" [tiab] OR "subsampling"[tiab] OR "selection of isolates"[tiab]) AND (phenotyp*[tiab]) AND (bacteri*[tiab]) AND ("machine learning"[tiab] OR prediction[tiab])',
 '(ABSTRACT:phylogen*) AND (ABSTRACT:"representative isolates" OR ABSTRACT:subsampling OR ABSTRACT:"isolate selection") AND (ABSTRACT:phenotyp*) AND (ABSTRACT:"machine learning" OR ABSTRACT:prediction)'),
("T3a","T3","knowledge-guided active learning rule disagreement sample selection",
 '"active learning"[tiab] AND ("knowledge"[tiab] OR "rule-based"[tiab] OR "expert rules"[tiab] OR mechanistic[tiab]) AND (disagree*[tiab] OR inconsisten*[tiab] OR violat*[tiab])',
 '(TITLE:"active learning" OR ABSTRACT:"active learning") AND (ABSTRACT:knowledge OR ABSTRACT:"rule-based" OR ABSTRACT:mechanistic) AND (ABSTRACT:disagree* OR ABSTRACT:inconsisten* OR ABSTRACT:violat*)'),
("T3b","T3","resistance mechanism catalogue discordance prioritise isolates phenotypic testing",
 '(discordan*[tiab]) AND ("whole genome sequencing"[tiab] OR WGS[tiab]) AND ("susceptibility"[tiab]) AND (prioriti*[tiab] OR "targeted"[tiab] OR "reflex"[tiab])',
 '(ABSTRACT:discordan*) AND (ABSTRACT:"whole genome sequencing" OR ABSTRACT:WGS) AND (ABSTRACT:susceptibility) AND (ABSTRACT:prioriti* OR ABSTRACT:reflex)'),
("T4a","T4","active learning distribution shift bacterial genomic prediction",
 '"active learning"[tiab] AND ("distribution shift"[tiab] OR "domain shift"[tiab] OR "covariate shift"[tiab] OR "domain adaptation"[tiab]) AND (genom*[tiab] OR bacteri*[tiab] OR microb*[tiab])',
 '(TITLE:"active learning" OR ABSTRACT:"active learning") AND (ABSTRACT:"distribution shift" OR ABSTRACT:"domain shift" OR ABSTRACT:"covariate shift" OR ABSTRACT:"domain adaptation") AND (ABSTRACT:genom* OR ABSTRACT:bacteri* OR ABSTRACT:microb*)'),
("T4b","T4","antimicrobial resistance prediction lineage shift domain adaptation population structure",
 '("antimicrobial resistance"[tiab]) AND ("machine learning"[tiab]) AND ("population structure"[tiab] OR lineage*[tiab]) AND (generali*[tiab] OR "out-of-distribution"[tiab] OR "domain adaptation"[tiab] OR "distribution shift"[tiab])',
 '(ABSTRACT:"antimicrobial resistance") AND (ABSTRACT:"machine learning") AND (ABSTRACT:"population structure" OR ABSTRACT:lineage*) AND (ABSTRACT:"out-of-distribution" OR ABSTRACT:"domain adaptation" OR ABSTRACT:"distribution shift")'),
("C1","C","selective phenotyping genetic mapping design",
 '"selective phenotyping"[tiab]','ABSTRACT:"selective phenotyping" OR TITLE:"selective phenotyping"'),
("C2","C","training population optimization genomic selection population structure CDmean",
 '("training population"[tiab] OR "training set"[tiab]) AND (optimi*[tiab]) AND ("genomic selection"[tiab] OR "genomic prediction"[tiab])',
 '(ABSTRACT:"training population" OR ABSTRACT:"training set") AND ABSTRACT:optimi* AND (ABSTRACT:"genomic selection" OR ABSTRACT:"genomic prediction")'),
("C3","C","active learning genomic selection which individuals to phenotype",
 '"active learning"[tiab] AND ("genomic selection"[tiab] OR "genomic prediction"[tiab] OR GWAS[tiab] OR "association study"[tiab])',
 '(TITLE:"active learning" OR ABSTRACT:"active learning") AND (ABSTRACT:"genomic selection" OR ABSTRACT:"genomic prediction" OR ABSTRACT:GWAS OR ABSTRACT:"association stud*")'),
("C4","C","phylogenetic paired comparison bacterial GWAS sister isolates discordant",
 '(bacteri*[tiab]) AND (GWAS[tiab] OR "genome-wide association"[tiab]) AND ("paired"[tiab] OR "sister"[tiab] OR "matched pairs"[tiab] OR convergen*[tiab]) AND (phylogen*[tiab])',
 '(ABSTRACT:bacteri*) AND (ABSTRACT:GWAS OR ABSTRACT:"genome-wide association") AND (ABSTRACT:paired OR ABSTRACT:sister OR ABSTRACT:convergen*) AND ABSTRACT:phylogen*'),
("C5","C","active learning spurious correlation confounding disambiguating examples",
 '"active learning"[tiab] AND (confound*[tiab] OR spurious[tiab] OR "shortcut"[tiab])',
 '(TITLE:"active learning" OR ABSTRACT:"active learning") AND (ABSTRACT:confound* OR ABSTRACT:spurious OR ABSTRACT:shortcut)'),
("C6","C","optimal experimental design sample selection residualized population structure D-optimal genotypes",
 '("optimal design"[tiab] OR "D-optimal"[tiab] OR "experimental design"[tiab]) AND ("population structure"[tiab] OR kinship[tiab] OR phylogen*[tiab]) AND (phenotyp*[tiab]) AND (select*[tiab])',
 '(ABSTRACT:"optimal design" OR ABSTRACT:"D-optimal") AND (ABSTRACT:"population structure" OR ABSTRACT:kinship OR ABSTRACT:phylogen*) AND ABSTRACT:phenotyp*'),
]
def pubmed(q):
    u="https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?"+urllib.parse.urlencode(dict(db="pubmed",term=q,retmode="json",retmax=15,sort="relevance"))
    d=json.loads(get(u))["esearchresult"]; ids=d.get("idlist",[]); n=int(d["count"]); out=[]
    if ids:
        time.sleep(0.4)
        s=json.loads(get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?"+urllib.parse.urlencode(dict(db="pubmed",id=",".join(ids),retmode="json"))))["result"]
        for i in ids: r=s[i]; out.append((r.get("title"),r.get("pubdate","")[:4],r.get("source"),"PMID"+i))
    return n,out
def epmc(q):
    u="https://www.ebi.ac.uk/europepmc/webservices/rest/search?"+urllib.parse.urlencode(dict(query=q,format="json",pageSize=15))
    d=json.loads(get(u)); return d.get("hitCount"),[(r.get("title"),r.get("pubYear"),r.get("journalTitle") or r.get("source"),r.get("doi") or r.get("id")) for r in d["resultList"]["result"]]
def epmc_ppr(q):  # bioRxiv/medRxiv preprints indexed by Europe PMC
    return epmc("("+q+") AND SRC:PPR")
def crossref(q):
    u="https://api.crossref.org/works?"+urllib.parse.urlencode({"query.bibliographic":q,"rows":15,"select":"DOI,title,issued,container-title"})
    d=json.loads(get(u))["message"]; return d["total-results"],[((r.get("title") or [""])[0],str((r.get("issued",{}).get("date-parts") or [[""]])[0][0]),(r.get("container-title") or [""])[0],r["DOI"]) for r in d["items"]]
def s2(q):
    u="https://api.semanticscholar.org/graph/v1/paper/search?"+urllib.parse.urlencode(dict(query=q,limit=15,fields="title,year,venue,externalIds"))
    d=json.loads(get(u,tries=5)); return d.get("total"),[(r["title"],r.get("year"),r.get("venue"),(r.get("externalIds") or {}).get("DOI") or r["paperId"]) for r in d.get("data",[])]
def openalex(q):
    u="https://api.openalex.org/works?"+urllib.parse.urlencode(dict(search=q,per_page=15,mailto="research-audit@example.invalid"))
    d=json.loads(get(u)); return d["meta"]["count"],[(r["title"],r.get("publication_year"),((r.get("primary_location") or {}).get("source") or {}).get("display_name"),r.get("doi") or r["id"]) for r in d["results"]]
def arxiv(q):
    terms=" AND ".join('all:"%s"'%t if " " in t else "all:%s"%t for t in q)
    u="https://export.arxiv.org/api/query?"+urllib.parse.urlencode(dict(search_query=terms,max_results=15))
    x=get(u); n=int(re.search(r"<opensearch:totalResults[^>]*>(\d+)",x).group(1))
    ents=re.findall(r"<entry>(.*?)</entry>",x,re.S)
    return n,[(re.sub(r"\s+"," ",re.search(r"<title>(.*?)</title>",e,re.S).group(1)),re.search(r"<published>(\d{4})",e).group(1),"arXiv",re.search(r"<id>(.*?)</id>",e).group(1)) for e in ents]
AX={"T1a":["active learning","antimicrobial resistance"],"T1b":["active learning","susceptibility"],"T1c":["active learning","tuberculosis"],
"T1d":["active learning","genotype","phenotype"],"T2a":["active learning","phylogenetic"],"T2b":["phylogenetic","subsampling","phenotype"],
"T3a":["active learning","knowledge","rule"],"T3b":["discordance","genome","susceptibility"],"T4a":["active learning","distribution shift","genomic"],
"T4b":["antimicrobial resistance","population structure"],"C1":["selective phenotyping"],"C2":["training population","genomic selection"],
"C3":["active learning","genomic selection"],"C4":["bacterial","GWAS","phylogenetic"],"C5":["active learning","spurious"],"C6":["optimal design","population structure"]}
src=sys.argv[1]; res={}
for qid,th,kw,pm,ep in Q:
    try:
        if src=="pubmed": n,o=pubmed(pm); qs=pm
        elif src=="epmc": n,o=epmc(ep); qs=ep
        elif src=="biorxiv_epmc": n,o=epmc_ppr(ep); qs=ep+" AND SRC:PPR"
        elif src=="crossref": n,o=crossref(kw); qs=kw
        elif src=="s2": n,o=s2(kw); qs=kw
        elif src=="openalex": n,o=openalex(kw); qs=kw
        elif src=="arxiv": n,o=arxiv(AX[qid]); qs=str(AX[qid])
        res[qid]=dict(theme=th,query=qs,n=n,top=o)
    except Exception as e:
        res[qid]=dict(theme=th,query=kw,n=None,err=str(e),top=[])
    print(src,qid,res[qid]["n"],res[qid].get("err",""),flush=True)
    time.sleep(1.2 if src!="s2" else 3.5)
json.dump(dict(source=src,utc=datetime.datetime.utcnow().isoformat(),results=res),open(f"res_{src}.json","w"),indent=1)
