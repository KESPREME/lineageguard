#!/bin/bash
# Wait for fetch_annotate.sh (resumable). Do not edit that script.
set -u
B=/workspace/lineageguard/al_redesign
LOG=$B/v6/wait_annotate.log
IDK=$(wc -l < $B/pilot_v51/assemblies/kp_ids.txt)
IDS=$(wc -l < $B/pilot_v51/assemblies/sa_ids.txt)
echo "WAIT_START $(date '+%Y-%m-%d %H:%M:%S IST') expect kp=$IDK sa=$IDS" | tee -a $LOG
fetch_pid() { pgrep -f 'bash /workspace/lineageguard/al_redesign/v51/fetch_annotate.sh' | head -1; }
count() { ls $B/pilot_v51/amrfinder/tsv/kp_*.tsv 2>/dev/null | wc -l; }
countsa() { ls $B/pilot_v51/amrfinder/tsv/sa_*.tsv 2>/dev/null | wc -l; }
done_line() { grep -q 'ALL_DONE' $B/pilot_v51/logs/fetch_annotate.log 2>/dev/null; }

while true; do
  kp=$(count); sa=$(countsa); pid=$(fetch_pid || true)
  echo "$(date '+%H:%M:%S IST') kp=$kp/$IDK sa=$sa/$IDS pid=${pid:-none}" | tee -a $LOG
  if done_line && [ -z "${pid:-}" ]; then
    echo "FETCH_COMPLETE $(date '+%Y-%m-%d %H:%M:%S IST')" | tee -a $LOG
    break
  fi
  if [ -z "${pid:-}" ]; then
    echo "FETCH_NOT_RUNNING resume $(date '+%Y-%m-%d %H:%M:%S IST')" | tee -a $LOG
    # resume original script only; it skips finished genomes
    nohup bash $B/v51/fetch_annotate.sh >> $B/pilot_v51/logs/fetch_annotate.log 2>&1 &
    echo "resumed pid=$!" | tee -a $LOG
    sleep 30
    continue
  fi
  sleep 60
done
echo READY_FOR_RETRY >> $LOG
