"""BioProject/lab-field completeness audit on the candidate pair (PLAN_v5 section 3 item 3
/ task step 1b). The Yu checkm metadata has no BioProject column, so we query the public
BV-BRC genome API (no login) for bioproject_accession on a sample of the pair's genomes."""
import json, urllib.request, urllib.parse, time, numpy as np, csv
BASE="/workspace/lineageguard/al_redesign"
SPLIT=f"{BASE}/data/AMR_prediction/clade_split/extend_E_coli/train_test_split_ciprofloxacin.tsv"
ids=[]
with open(SPLIT) as fh:
    rd=csv.reader(fh,delimiter="\t"); next(rd)
    for r in rd:
        if r and r[0][0].isdigit(): ids.append(r[0])
import random; random.seed(11); sample=random.sample(ids, min(300,len(ids)))
def q(batch):
    expr="or("+",".join(f"eq(genome_id,{g})" for g in batch)+")"
    url=("https://www.bv-brc.org/api/genome/?"+expr+
         "&select(genome_id,bioproject_accession,sequencing_center)&limit(1000)&http_accept=application/json")
    req=urllib.request.Request(url,headers={"Accept":"application/json"})
    return json.load(urllib.request.urlopen(req,timeout=60))
recs=[]
for i in range(0,len(sample),50):
    try:
        recs+=q(sample[i:i+50]); 
    except Exception as e:
        print("batch err",e)
    time.sleep(0.3)
have_bp=sum(1 for r in recs if r.get("bioproject_accession"))
have_sc=sum(1 for r in recs if r.get("sequencing_center"))
from collections import Counter
bpc=Counter(r.get("bioproject_accession","NA") for r in recs)
top=bpc.most_common(5)
out=dict(pair="E.coli-ciprofloxacin", n_sampled=len(sample), n_returned=len(recs),
         bioproject_populated_frac=have_bp/len(recs) if recs else 0,
         sequencing_center_populated_frac=have_sc/len(recs) if recs else 0,
         max_single_bioproject_frac=(top[0][1]/len(recs)) if recs else 0,
         top_bioprojects=top)
json.dump(out,open(f"{BASE}/pilot_v5/bioproject_audit.json","w"),indent=1)
print(json.dumps(out,indent=1))
print("AUDIT_DONE")
