#!/bin/bash
set -u
OUT=pilot_v5/bench_assemblies
mkdir -p "$OUT"
dl(){ local sp=$1 g=$2; local f="$OUT/${sp}_${g}.fna";
  if [ -s "$f" ]; then echo "skip $f"; return; fi
  sz=$(curl -s "https://www.bv-brc.org/api/genome_sequence/?eq(genome_id,$g)&http_accept=application/dna+fasta&limit(5000)" -o "$f" -w "%{size_download}")
  echo "$sp $g size=$sz"; }
while read g; do dl ec "$g"; done < pilot_v5/bench_ec_ids.txt
while read g; do dl kp "$g"; done < pilot_v5/bench_kp_ids.txt
while read g; do dl sa "$g"; done < pilot_v5/bench_sa_ids.txt
echo DONE_DOWNLOAD
