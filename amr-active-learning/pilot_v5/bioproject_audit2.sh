#!/bin/bash
SPLIT=data/AMR_prediction/clade_split/extend_E_coli/train_test_split_ciprofloxacin.tsv
mapfile -t ALL < <(grep -oE '^[0-9]+\.[0-9]+' "$SPLIT")
# deterministic sample of 300
SAMPLE=($(printf '%s\n' "${ALL[@]}" | awk 'NR%15==1' | head -300))
echo "sampled ${#SAMPLE[@]} of ${#ALL[@]}"
> pilot_v5/bioproject_records.json
tot=0; bp=0; sc=0
for ((i=0;i<${#SAMPLE[@]};i+=50)); do
  batch=$(IFS=,; echo "${SAMPLE[*]:i:50}")
  r=$(curl -s --max-time 60 "https://www.bv-brc.org/api/genome/?in(genome_id,($batch))&select(genome_id,bioproject_accession,sequencing_center)&limit(1000)&http_accept=application/json" -H "Accept: application/json")
  echo "$r" >> pilot_v5/bioproject_records.json
  n=$(echo "$r" | grep -o '"genome_id"' | wc -l)
  b=$(echo "$r" | grep -o '"bioproject_accession"' | wc -l)
  s=$(echo "$r" | grep -o '"sequencing_center"' | wc -l)
  tot=$((tot+n)); bp=$((bp+b)); sc=$((sc+s))
  sleep 0.3
done
echo "returned=$tot bioproject_populated=$bp sequencing_center_populated=$sc"
python3 - "$tot" "$bp" "$sc" <<'PY'
import sys,json
tot,bp,sc=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3])
out=dict(pair="E.coli-ciprofloxacin",n_returned=tot,
  bioproject_populated_frac=round(bp/tot,4) if tot else 0,
  sequencing_center_populated_frac=round(sc/tot,4) if tot else 0,
  note="Yu checkm metadata has no BioProject column; queried BV-BRC public genome API (no login).")
json.dump(out,open("pilot_v5/bioproject_audit.json","w"),indent=1)
print(json.dumps(out,indent=1))
PY
echo AUDIT_DONE
