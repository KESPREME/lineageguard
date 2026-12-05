import json,urllib.request,urllib.parse,re,time,html
refs=[("hicks2019","10.1371/journal.pcbi.1007349"),("moradigaravand2018","10.1371/journal.pcbi.1006258"),("napier2020","10.1186/s13073-020-00817-3"),("manson2017","10.1038/ng.3767"),("brossier2011","10.1128/aac.01030-10"),("laurent2025","10.1128/spectrum.02157-24"),("hermans2026","10.1128/spectrum.01821-26")]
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
open("bib_crossref3.bib","w").write("\n".join(out)); open("bib_log.tsv","a").write("\n".join(log)+"\n")
print(len(out))
