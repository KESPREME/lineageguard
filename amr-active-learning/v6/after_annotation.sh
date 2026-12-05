#!/bin/bash
# PLAN_v6.0 steps 3–5. Safe to re-run. Do not start the 60-seed evaluation.
# Usage, after annotation has finished (or to resume a stopped fetch):
#   bash /workspace/lineageguard/al_redesign/v6/after_annotation.sh
#
# Annotation is finished when the fetch log contains ALL_DONE and
# fetch_annotate.sh is not running. See finished() below.
set -euo pipefail
B=/workspace/lineageguard/al_redesign
LG=$B/lgal
PY=$LG/.venv/bin/python
export PYTHONPATH=$LG
LOG=$B/v6/after_annotation.log
FAIL=$B/v6/PRELOCK_FAIL.md
TSV=$B/pilot_v51/amrfinder/tsv
FLOG=$B/pilot_v51/logs/fetch_annotate.log
IDK=$B/pilot_v51/assemblies/kp_ids.txt
IDS=$B/pilot_v51/assemblies/sa_ids.txt
N_KP=$(wc -l < "$IDK")
N_SA=$(wc -l < "$IDS")

log(){ echo "$(date '+%Y-%m-%d %H:%M:%S IST') $*" | tee -a "$LOG"; }
fail(){
  mkdir -p "$B/v6"
  {
    echo "# PRE-LOCK FAIL"
    echo
    echo "Time: $(date '+%Y-%m-%d %H:%M:%S IST') (Asia/Calcutta)"
    echo
    echo "$*"
    echo
    echo "PLAN_v6.0 was NOT locked and no evaluation was started."
    echo "The 5-seed screen was not started."
  } | tee "$FAIL"
  log "FAIL: $*"
  exit 1
}

fetch_pid(){ pgrep -f 'bash /workspace/lineageguard/al_redesign/v51/fetch_annotate.sh' | head -1 || true; }
all_done(){ grep -q 'ALL_DONE' "$FLOG" 2>/dev/null; }
n_kp_tsv(){ find "$TSV" -maxdepth 1 -type f -name 'kp_*.tsv' | wc -l; }
n_sa_tsv(){ find "$TSV" -maxdepth 1 -type f -name 'sa_*.tsv' | wc -l; }

finished(){
  all_done && [ -z "$(fetch_pid)" ]
}

wait_or_resume(){
  if finished; then
    log "annotation already finished (ALL_DONE and no fetch process)"
    return 0
  fi
  local pid
  pid=$(fetch_pid)
  if [ -z "$pid" ]; then
    log "fetch not running and ALL_DONE missing; resuming v51/fetch_annotate.sh (skips finished genomes)"
    nohup bash "$B/v51/fetch_annotate.sh" >> "$FLOG" 2>&1 &
    log "resumed pid=$!"
    sleep 5
  else
    log "fetch still running pid=$pid; waiting"
  fi
  while ! finished; do
    log "waiting kp=$(n_kp_tsv)/$N_KP sa=$(n_sa_tsv)/$N_SA pid=$(fetch_pid)"
    sleep 60
  done
  log "annotation finished kp=$(n_kp_tsv)/$N_KP sa=$(n_sa_tsv)/$N_SA"
}

require(){ [ -e "$1" ] || fail "required file missing: $1"; }

# --- already locked? ---
if [ -f "$B/PLAN_v6.0.lock" ] && [ -f "$LG/docs/PLAN_v6.0.lock" ]; then
  log "already locked; skipping lock. Will run the 5-seed screen if needed."
  SKIP_LOCK=1
else
  SKIP_LOCK=0
fi

log "after_annotation start SKIP_LOCK=$SKIP_LOCK"
wait_or_resume

# --- §3.1 one retry of still-invalid genomes (same command and versions) ---
if [ ! -f "$B/v6/retry_annotate.json" ]; then
  log "retrying invalid annotations once"
  (cd "$LG" && "$PY" run_retry_annotate.py) | tee -a "$LOG"
else
  log "retry_annotate.json already present; not repeating the retry"
fi

# --- verify pre-lock items 1–4 still hold, then item 6 and missingness ---
require "$B/PLAN_v6.0.md"
require "$B/v6/catalogue_lists.tsv"
require "$B/v6/catalogue_lists.sha256"
require "$B/v6/timing_ecoli.json"
PLAN_SHA=$(sha256sum "$B/PLAN_v6.0.md" | awk '{print $1}')
LIST_SHA=$(awk '{print $1}' "$B/v6/catalogue_lists.sha256")
LIST_SHA_NOW=$(sha256sum "$B/v6/catalogue_lists.tsv" | awk '{print $1}')
[ "$LIST_SHA" = "$LIST_SHA_NOW" ] || fail "catalogue_lists.tsv hash mismatch: recorded $LIST_SHA now $LIST_SHA_NOW"
[ "$PLAN_SHA" = "d29adddce69acf11159903b3731abbcdfe1fd0434ade797deee95331d235aee8" ] || \
  fail "PLAN_v6.0.md sha256 is $PLAN_SHA, not the pre-implementation fingerprint d29adddc…aee8 (plan file was changed after the cosmetic-only r3 copy)"

log "running unit tests"
(cd "$LG/tests" && PYTHONPATH=.. "$PY" run_tests.py | tee "$B/v6/unit_tests_after_annotation.log")
tail -1 "$B/v6/unit_tests_after_annotation.log" | grep -q '14/14 passed' \
  || fail "unit tests did not report 14/14 passed (see v6/unit_tests_after_annotation.log)"

log "schema-only dry-run (PLAN_v6.0 §10 item 6)"
set +e
(cd "$LG" && "$PY" run_dryrun_v60.py) | tee "$B/v6/dryrun_stdout.log"
DRC=${PIPESTATUS[0]}
set -e
require "$B/v6/dryrun_schema_report.json"
PARSE_OK=$("$PY" -c 'import json; print(json.load(open("'"$B"'/v6/dryrun_schema_report.json"))["parse_ok"])')
[ "$PARSE_OK" = "True" ] || fail "dry-run parse_ok is not True (exit=$DRC). See v6/dryrun_schema_report.txt"
DRY_SHA=$(sha256sum "$B/v6/dryrun_schema_report.txt" | awk '{print $1}')
log "dry-run PARSE_OK sha256=$DRY_SHA"

log "missingness caps (PLAN_v6.0 §3.1)"
(cd "$LG" && "$PY" run_missingness_v60.py) | tee -a "$LOG"
require "$B/v6/missingness_v60.json"

# --- lock + commit only if every §10 item passed ---
if [ "$SKIP_LOCK" = "0" ]; then
  log "all pre-lock checks passed; committing code then writing the lock"
  # Author matches the v5.1 lock commit.
  export GIT_AUTHOR_NAME="LineageGuard"
  export GIT_AUTHOR_EMAIL="lgal@localhost"
  export GIT_COMMITTER_NAME="LineageGuard"
  export GIT_COMMITTER_EMAIL="lgal@localhost"
  cp -a "$B/PLAN_v6.0.md" "$LG/docs/PLAN_v6.0.md"
  cp -a "$B/v6/catalogue_lists.tsv" "$B/v6/catalogue_lists.sha256" "$LG/docs/"
  mkdir -p "$LG/docs/v6"
  [ -f "$B/v6/dryrun_schema_report.sha256" ] || sha256sum "$B/v6/dryrun_schema_report.txt" | awk '{print $1"  dryrun_schema_report.txt"}' > "$B/v6/dryrun_schema_report.sha256"
  cp -a "$B/v6/timing_ecoli.json" "$B/v6/timing_ecoli.log" "$B/v6/timing_projection.txt" \
        "$B/v6/DEVIATIONS.md" "$B/v6/dryrun_schema_report.txt" "$B/v6/dryrun_schema_report.json" \
        "$B/v6/dryrun_schema_report.sha256" "$B/v6/missingness_v60.json" \
        "$B/v6/catalogue_lists.tsv" "$B/v6/catalogue_lists.sha256" "$LG/docs/v6/"

  cd "$LG"
  git add docs/PLAN_v6.0.md docs/catalogue_lists.tsv docs/catalogue_lists.sha256 docs/v6 \
          lgal tests tests/fixtures run_dryrun_v60.py run_retry_annotate.py run_screen_v60.py \
          run_timing_ecoli_v60.py run_missingness_v60.py .gitignore
  git status -sb | tee -a "$LOG"
  if git diff --cached --quiet; then
    log "no staged changes for C1; using current HEAD as code commit"
    C1=$(git rev-parse HEAD)
  else
    git commit -m "PLAN_v6.0 implementation (pre-lock): AMRFinderPlus catalogue, B1s, PPLD, screen, tests"
    C1=$(git rev-parse HEAD)
  fi
  log "code commit C1=$C1"

  LOCK_AT=$(date '+%Y-%m-%d %H:%M:%S IST')
  cat > "$B/PLAN_v6.0.lock" <<LOCK
file: PLAN_v6.0.md
sha256: $PLAN_SHA
catalogue_lists: v6/catalogue_lists.tsv
catalogue_lists_sha256: $LIST_SHA
dryrun_report: v6/dryrun_schema_report.txt
dryrun_sha256: $DRY_SHA
lgal_commit: $C1
locked_at: $LOCK_AT (UTC+05:30)
status: pre-registered internal development study (PLAN_v6.0 §0). Not confirmatory. No retroactive upgrade.
note: locked after the §10 checklist. Sealed outer labels were not opened. No 60-seed evaluation was started at lock.
LOCK
  cp -a "$B/PLAN_v6.0.lock" "$LG/docs/PLAN_v6.0.lock"
  git add docs/PLAN_v6.0.lock
  git commit -m "PLAN_v6.0.lock (plan sha256 $PLAN_SHA, lgal $C1)"
  C2=$(git rev-parse HEAD)
  log "lock commit C2=$C2"
  cat "$B/PLAN_v6.0.lock" | tee -a "$LOG"
else
  log "lock already present; not rewriting it"
fi

# --- 5-seed screen only; never the 60-seed evaluation ---
if [ -f "$B/v6/screen_v60.json" ] && grep -q '"SCREEN_DONE"\|"outcome"' "$B/v6/screen_v60.json"; then
  if grep -q '"outcome"' "$B/v6/screen_v60.json"; then
    log "screen_v60.json already has an outcome; not re-running"
    "$PY" -c 'import json; d=json.load(open("'"$B"'/v6/screen_v60.json")); print("OUTCOME", d.get("outcome"), d.get("reason"))'
    exit 0
  fi
fi
log "starting 5-seed headroom screen only (seeds 101,103,107,109,113). No 60-seed evaluation."
(cd "$LG" && "$PY" -u run_screen_v60.py) | tee -a "$LOG"
log "after_annotation done"
