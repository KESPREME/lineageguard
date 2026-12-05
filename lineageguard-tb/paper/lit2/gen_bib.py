import json,urllib.request,urllib.parse,re,time,html
refs=[("who2021catalogue",None),("who2023catalogue",None),("who2026catalogue3",None),
("walker2022who","10.1016/S2666-5247(21)00301-3"),("cryptic2022compendium","10.1371/journal.pbio.3001721"),("cryptic2022gwas","10.1371/journal.pbio.3001755"),
("cryptic2018nejm","10.1056/NEJMoa1800474"),("cryptic2024kmer","10.1371/journal.pcbi.1012260"),("hall2022who","10.1016/S2666-5247(22)00151-3"),
("phelan2019tbprofiler","10.1186/s13073-019-0650-x"),("coll2015tbprofiler","10.1186/s13073-015-0164-0"),("bradley2015mykrobe","10.1038/ncomms10063"),("hunt2019mykrobe","10.12688/wellcomeopenres.15603.1"),
("mahe2019","10.7717/peerj.6857"),("groschel2021gentb","10.1186/s13073-021-00953-4"),("kouchaki2019","10.1093/bioinformatics/bty949"),("chen2019wdnn","10.1016/j.ebiom.2019.04.016"),
("green2022cnn","10.1038/s41467-022-31236-0"),("kuang2022","10.1038/s41598-022-06449-4"),("kulkarni2025regression","10.1038/s41467-025-57174-1"),("kulkarni2026cnn","10.1038/s41467-026-72225-x"),
("chen2025ensemble","10.1186/s13073-025-01458-0"),("saliba2025gam","10.1038/s41467-025-58214-6"),("billows2023","10.1093/bioinformatics/btad428"),("yu2025","10.1371/journal.pbio.3003539"),
("tasmin2026bigtb","10.64898/2026.01.30.702134"),("vp2026tbbench","10.64898/2026.04.08.717138"),("peng2026meta","10.3390/microorganisms14081824"),
("merker2020phylo","10.1186/s13073-020-00726-5"),("maitre2022eth","10.3390/microorganisms10071436"),("oppong2019","10.1186/s12864-019-5615-3"),("farhat2013","10.1038/ng.2747"),
("farhat2016","10.1164/rccm.201510-2091OC"),("farhat2019gwas","10.1038/s41467-019-10110-6"),("coll2018","10.1038/s41588-017-0029-0"),("libiseller2020","10.1371/journal.pcbi.1008518"),
("lai2020","10.1177/1176934320944932"),("lees2018pyseer","10.1093/bioinformatics/bty539"),("earle2016","10.1038/nmicrobiol.2016.41"),("firth1993","10.1093/biomet/80.1.27"),("price2006","10.1038/ng1847"),
("coll2014barcode","10.1038/ncomms5812"),("hunt2022minos","10.1186/s13059-022-02714-x"),("hall2022rasusa","10.21105/joss.03941"),
("collins2024tripodai","10.1136/bmj-2023-078378"),("moons2025probastai","10.1136/bmj-2024-082505"),("kleppe2023protocols","10.1038/s42256-023-00774-7"),("gallitto2025registered","10.1093/gigascience/giaf036"),
("smartt2022","10.1186/s13063-022-06793-w")]
def tex(s):
    s=html.unescape(re.sub(r"\s+"," ",re.sub(r"</?i>","",s or ""))).strip()
    return s.replace("&","\\&").replace("%","\\%").replace("_","\\_")
out=[];log=[]
for key,doi in refs:
    if not doi: continue
    url="https://api.crossref.org/works/"+urllib.parse.quote(doi)
    m=json.load(urllib.request.urlopen(urllib.request.Request(url,headers={"User-Agent":"lg-litcheck/1.0"}),timeout=40))["message"]
    au=[]
    for a in m.get("author",[]):
        if a.get("family"): au.append(f"{a['family']}, {a.get('given','')}".strip(", "))
        elif a.get("name"): au.append("{"+a["name"]+"}")
    if not au: au=["{CRyPTIC Consortium}"]
    yr=(m.get("published-print") or m.get("published-online") or m.get("issued"))["date-parts"][0][0]
    typ=m.get("type")
    f={"author":" and ".join(tex(x) if not x.startswith("{") else x for x in au),"title":"{"+tex(m["title"][0])+"}","year":str(yr),"doi":doi,"url":"https://doi.org/"+doi}
    venue=tex((m.get("container-title") or [""])[0])
    if typ=="posted-content":
        et="misc"; f["howpublished"]=(m.get("institution",[{}])[0].get("name") if m.get("institution") else "")or tex(m.get("publisher","")); f["note"]="Preprint, not peer reviewed"
        if "64898" in doi or "10.1101" in doi: f["howpublished"]="bioRxiv/medRxiv preprint"
    else:
        et="article"; f["journal"]=venue
        for k in ["volume","issue","page"]:
            if m.get(k): f["number" if k=="issue" else ("pages" if k=="page" else k)]=m[k].replace("-","--") if k=="page" else m[k]
        if not m.get("page") and m.get("article-number"): f["pages"]=m["article-number"]
    body=",\n".join(f"  {k:<12}= {{{v}}}" if not v.startswith("{") else f"  {k:<12}= {v}" for k,v in f.items())
    out.append(f"@{et}{{{key},\n{body}\n}}\n"); log.append(f"{key}\t{doi}\t{url}\t{tex(m['title'][0])[:90]}")
    time.sleep(0.25)
open("bib_crossref.bib","w").write("\n".join(out)); open("bib_log.tsv","w").write("\n".join(log)+"\n")
print(len(out))
