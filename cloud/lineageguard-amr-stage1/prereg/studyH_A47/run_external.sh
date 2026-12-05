#!/bin/bash
# Study H external genotyping run, pipeline tg-v2.1-A47. DO NOT START until amendment A47 is committed AND bridge 2 (seed 20261115) PASSES.
# Input: /workspace/tg/prod/external_manifest.csv (accession-only: sample_id, kind, runs, genome_id, cohort; no phenotype column exists).
# run_batch.py reads only sample_id/kind/runs/genome_id. Nothing here opens any label or phenotype file.
# A47 parameters (pre-specified): --min-frs 0.75 --min-alt 5 --depth 60 (cap), genome-order check, full-file fallback, QC after full file,
# report-only mixed-site count, PAIRING_FALLBACK / GENOME_ORDERED / FULL_FILE_RETRY / QC_EXCLUDED flags in external/batch.log.
# Launch:  CONFIRM_A47_COMMITTED=1 nohup /workspace/tg/run_external.sh > /workspace/tg/external.log 2>&1 &
# Resumable: re-run the same command after any interruption.
set -euo pipefail
cd /workspace/tg
[ "${CONFIRM_A47_COMMITTED:-0}" = "1" ] || { echo "Refusing: set CONFIRM_A47_COMMITTED=1 after amendment A47 is committed."; exit 1; }
python3 -c "import json,sys; g=json.load(open('/workspace/tg/bridge2/bridge2_gate.json')); sys.exit(0 if g.get('PASS') and g.get('VERDICT')=='PASS' else 1)" || { echo "Refusing: bridge-2 gate not PASS"; exit 1; }
grep -q "VERSION='tg-v2.1-A47'" run_batch.py || { echo "Refusing: run_batch.py is not tg-v2.1-A47"; exit 1; }
M=/workspace/tg/prod/external_manifest.csv
python3 - "$M" <<'PY'
import csv,sys,re
h=next(csv.reader(open(sys.argv[1])))
bad=[c for c in h if re.search(r'pheno|label|resist|suscep|eth$|^eth|mic|dst|outcome',c,re.I)]
assert not bad, f'manifest has forbidden columns {bad}'
assert h==['sample_id','kind','runs','genome_id','cohort'], h
PY
mkdir -p /workspace/tg/external
sha256sum $M run_batch.py prod/geno.py prod/build_genotype_table.py > /workspace/tg/external/inputs.sha256
P=/workspace/tg/mamba/envs/tg/bin/python
$P run_batch.py --manifest $M --out /workspace/tg/external --parallel 4 --depth 60 --min-frs 0.75 --min-alt 5 --max-attempts 3 --passes 3
$P prod/build_genotype_table.py /workspace/tg/external $M
echo EXTERNAL_FINISHED $(date)
