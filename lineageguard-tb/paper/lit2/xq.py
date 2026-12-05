import json,sys,urllib.request,urllib.parse
for q in sys.argv[1:]:
    url="https://api.crossref.org/works?"+urllib.parse.urlencode({"query.bibliographic":q,"rows":3})
    d=json.load(urllib.request.urlopen(urllib.request.Request(url,headers={"User-Agent":"lg/1.0"}),timeout=40))
    print("#",q)
    for m in d["message"]["items"]:
        au="; ".join(a.get("family","") for a in m.get("author",[])[:5])
        yr=(m.get("published-print") or m.get("published-online") or m.get("issued"))["date-parts"][0][0]
        print("  ",m["DOI"],"|",(m.get("title") or [""])[0][:110],"|",au,"|",(m.get("container-title") or [""])[0],"|",yr)
