#!/bin/bash
# BV-BRC public genome_sequence API (no login) -> AMRFinderPlus 4.2.7 --organism. Resumable; per-genome checkpoints.
# Only Kp/Sa genome IDs from Yu Mendeley split tables (clade_* rows, R/S, screenable pairs).
set -u
B=/workspace/lineageguard/al_redesign; A=$B/pilot_v51/assemblies; R=$B/pilot_v51/amrfinder
export PATH=$B/amrfinder_env/bin:$PATH B A R
mkdir -p $A/fna $R/tsv $R/log
one(){ sp=$1; g=$2; org=$([ $sp = kp ] && echo Klebsiella_pneumoniae || echo Staphylococcus_aureus)
  f=$A/fna/${sp}_$g.fna; o=$R/tsv/${sp}_$g.tsv
  [ -s "$o" ] && { echo "SKIP $sp $g"; return; }
  if ! { [ -s "$f" ] && head -c1 "$f" | grep -q '>'; }; then
    for t in 1 2 3; do
      code=$(curl -s --max-time 300 "https://www.bv-brc.org/api/genome_sequence/?eq(genome_id,$g)&http_accept=application/dna+fasta&limit(5000)" -o "$f" -w "%{http_code}")
      [ "$code" = 200 ] && [ -s "$f" ] && head -c1 "$f" | grep -q '>' && break
      sleep $((t*10)); done
  fi
  if ! { [ -s "$f" ] && head -c1 "$f" | grep -q '>'; }; then rm -f "$f"; echo "NOFASTA $sp $g http=$code"; return; fi
  sz=$(stat -c%s "$f"); s=$(date +%s)
  if amrfinder -n "$f" --organism $org --plus -d $B/amrfinder_db/latest --threads 2 --name $g -o "$o.tmp" > $R/log/${sp}_$g.log 2>&1; then
    mv "$o.tmp" "$o"; echo "OK $sp $g bytes=$sz amr_s=$(( $(date +%s)-s ))"
  else echo "AMRFAIL $sp $g"; fi; }
export -f one
for sp in sa kp; do sed "s/^/$sp /" $A/${sp}_ids.txt; done | xargs -P 3 -n 2 bash -c 'one "$0" "$1"'
echo "ALL_DONE $(date)"
