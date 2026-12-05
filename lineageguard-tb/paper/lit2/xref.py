import json,sys,urllib.request,urllib.parse,time
out={}
for doi in sys.argv[1:]:
    url="https://api.crossref.org/works/"+urllib.parse.quote(doi)
    try:
        r=urllib.request.urlopen(urllib.request.Request(url,headers={"User-Agent":"lg-litcheck/1.0 (mailto:none@example.org)"}),timeout=30)
        m=json.load(r)["message"]
        au="; ".join(f"{a.get('family','')}, {a.get('given','')}" for a in m.get("author",[])[:6])+("; ..." if len(m.get("author",[]))>6 else "")
        if not m.get("author") and m.get("editor"): au="(no author list)"
        yr=(m.get("published-print") or m.get("published-online") or m.get("issued"))["date-parts"][0][0]
        out[doi]=dict(ok=True,url=url,title=(m.get("title") or [""])[0],authors=au,venue=(m.get("container-title") or [""])[0],year=yr,volume=m.get("volume"),issue=m.get("issue"),page=m.get("page") or m.get("article-number"),type=m.get("type"),publisher=m.get("publisher"))
    except Exception as e:
        out[doi]=dict(ok=False,url=url,err=str(e))
    time.sleep(0.3)
for d,v in out.items():
    print(json.dumps({d:v},ensure_ascii=False))
