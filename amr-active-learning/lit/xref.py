import sys,json,urllib.request,urllib.parse
for d in sys.argv[1:]:
  try:
    r=urllib.request.Request("https://api.crossref.org/works/"+urllib.parse.quote(d),headers={'User-Agent':'research-check/1.0 (mailto:none@example.org)'})
    m=json.load(urllib.request.urlopen(r,timeout=30))['message']
    au=[(x.get('family') or x.get('name','')) for x in m.get('author',[])]
    print(d,'|',(m.get('title') or [''])[0][:120],'|',(m.get('container-title') or [m.get('publisher','')])[0][:70],'|',m.get('issued',{}).get('date-parts'),'|',', '.join(au[:6])+(' et al.' if len(au)>6 else ''),'| vol',m.get('volume'),'pp',m.get('page') or m.get('article-number'), '| type',m.get('type'))
  except Exception as e:
    try:
      r=urllib.request.Request("https://doi.org/"+d,headers={'Accept':'application/vnd.citationstyles.csl+json'})
      m=json.load(urllib.request.urlopen(r,timeout=30))
      print(d,'| [DataCite/CSL]',m.get('title'),'|',m.get('publisher'),'|',m.get('issued'),'|',[x.get('family') for x in m.get('author',[])],'| version',m.get('version'))
    except Exception as e2: print(d,'| NOT RESOLVED',e,e2)
