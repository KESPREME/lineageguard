import json,urllib.request,urllib.parse,time
Q=["active learning antimicrobial resistance whole genome sequencing prediction",
"active learning antimicrobial susceptibility genome",
"active learning tuberculosis drug resistance",
"active learning bacterial phylogeny lineage batch selection",
"adaptive design selecting isolates phenotyping bacterial GWAS",
"active learning distribution shift genomic prediction bacteria",
"active learning antimicrobial resistance catalogue knowledge-guided",
"training set selection population structure antimicrobial resistance prediction"]
out={}
for i,q in enumerate(Q,1):
  u="https://api.openalex.org/works?"+urllib.parse.urlencode({"search":q,"filter":"from_publication_date:2015-01-01","per-page":"15","mailto":"x@example.org"})
  try:
    d=json.load(urllib.request.urlopen(u,timeout=30))
    out[q]=[(w["title"],w.get("publication_year"),w.get("doi"),w.get("cited_by_count")) for w in d["results"]]
  except Exception as e: out[q]=str(e)
  time.sleep(1)
json.dump(out,open("openalex.json","w"),indent=1)
for q,r in out.items():
  print("##",q)
  if isinstance(r,str): print(r); continue
  for t in r: print(" -",t)
