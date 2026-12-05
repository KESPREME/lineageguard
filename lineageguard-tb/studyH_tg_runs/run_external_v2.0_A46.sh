#!/bin/bash
# Study H external genotyping run. DO NOT START until the pre-registration amendment (pipeline change) is committed.
# Input: /workspace/tg/prod/external_manifest.csv (accession-only: sample_id, kind, runs, genome_id, cohort; no phenotype column exists).
# run_batch.py reads only sample_id/kind/runs/genome_id. Nothing here opens any label or phenotype file.
# Launch:  CONFIRM_AMENDMENT_COMMITTED=1 nohup /workspace/tg/run_external.sh > /workspace/tg/external.log 2>&1 &
# Resumable: re-run the same command after any interruption.
set -euo pipefail
cd /workspace/tg
[ "${CONFIRM_AMENDMENT_COMMITTED:-0}" = "1" ] || { echo "Refusing: set CONFIRM_AMENDMENT_COMMITTED=1 after the amendment is committed."; exit 1; }
python3 -c "import json,sys; g=json.load(open('/workspace/tg/bridge100/bridge_gate.json')); sys.exit(0 if g.get('PASS') else 1)" || { echo "Refusing: bridge gate not PASS"; exit 1; }
M=/workspace/tg/prod/external_manifest.csv
python3 - "$M" <<'PY'
import csv,sys,re
h=next(csv.reader(open(sys.argv[1])))
bad=[c for c in h if re.search(r'pheno|label|resist|suscep|eth$|^eth|mic|dst|outcome',c,re.I)]
assert not bad, f'manifest has forbidden columns {bad}'
assert h==['sample_id','kind','runs','genome_id','cohort'], h
PY
sha256sum $M > /workspace/tg/external/manifest.sha256 2>/dev/null || { mkdir -p /workspace/tg/external; sha256sum $M > /workspace/tg/external/manifest.sha256; }
P=/workspace/tg/mamba/envs/tg/bin/python
$P run_batch.py --manifest $M --out /workspace/tg/external --parallel 3 --depth 60 --max-attempts 3 --passes 3
$P prod/build_genotype_table.py /workspace/tg/external $M
echo EXTERNAL_FINISHED $(date)
