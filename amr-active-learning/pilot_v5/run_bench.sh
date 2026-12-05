#!/bin/bash
set -u
cd /workspace/lineageguard/al_redesign
export PATH="$PWD/amrfinder_env/bin:$PATH"
export LD_LIBRARY_PATH="$PWD/amrfinder_env/lib:${LD_LIBRARY_PATH:-}"
DB="$PWD/amrfinder_db/2026-10-29.1"
OUT=pilot_v5/bench_amrfinder
mkdir -p "$OUT"
declare -A ORG=( [ec]=Escherichia [kp]=Klebsiella_pneumoniae [sa]=Staphylococcus_aureus )
RES=pilot_v5/bench_amrfinder/timing_results.tsv
echo -e "species\tgenome\torganism\tthreads\twall_s\tpeak_rss_kb\thits" > "$RES"
for sp in ec kp sa; do
  org=${ORG[$sp]}
  for f in pilot_v5/bench_assemblies/${sp}_*.fna; do
    g=$(basename "$f" .fna)
    # 1-thread timed run with /usr/bin/time for peak RSS
    /usr/bin/time -v amrfinder -n "$f" --organism "$org" -d "$DB" --threads 1 -o "$OUT/${g}.tsv" > "$OUT/${g}.stdout" 2> "$OUT/${g}.time"
    wall=$(grep "wall clock" "$OUT/${g}.time" | grep -oE "[0-9:.]+$" | awk -F: '{if(NF==3)print $1*3600+$2*60+$3; else if(NF==2)print $1*60+$2; else print $1}')
    rss=$(grep "Maximum resident" "$OUT/${g}.time" | grep -oE "[0-9]+$")
    hits=$(($(wc -l < "$OUT/${g}.tsv")-1))
    echo -e "${sp}\t${g}\t${org}\t1\t${wall}\t${rss}\t${hits}" >> "$RES"
    echo "done $sp $g wall=$wall rss=$rss hits=$hits"
  done
done
echo BENCH_DONE
