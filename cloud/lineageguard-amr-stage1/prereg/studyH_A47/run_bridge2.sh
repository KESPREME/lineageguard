#!/bin/bash
# Bridge 2 (A47, seed 20261115). ONE-SHOT. Start only after A47 is committed. Resumable.
# Launch: CONFIRM_A47_COMMITTED=1 nohup /workspace/tg/run_bridge2.sh > /workspace/tg/bridge2.log 2>&1 &
set -euo pipefail
cd /workspace/tg
[ "${CONFIRM_A47_COMMITTED:-0}" = "1" ] || { echo "Refusing: set CONFIRM_A47_COMMITTED=1 after amendment A47 is committed."; exit 1; }
P=/workspace/tg/mamba/envs/tg/bin/python; O=/workspace/tg/bridge2; mkdir -p $O
export SCORER_CMD="${SCORER_CMD:-PATH=/workspace/tg/scorer/venv/bin:\$PATH /workspace/tg/scorer/studyh_scorer/score.sh {input} --out {output}}"
export SCORER_STAGE1_COL="${SCORER_STAGE1_COL:-stage1}"
(cd /workspace/tg/scorer/studyh_scorer && sha256sum -c --quiet SHA256SUMS) || { echo "Refusing: scorer bundle fails SHA256SUMS"; exit 1; }
sha256sum prod/bridge2_manifest.csv prod/bridge2_replacements.csv run_batch.py prod/geno.py prod/bridge2_gate.py prod/BRIDGE2_GATE_PRESPEC.md > $O/inputs.sha256
$P prod/bridge2_gate.py $O --plan
for i in $(seq 1 11); do   # each loop runs newly activated replacements (at most 10 exist)
  $P run_batch.py --manifest $O/bridge2_run_manifest.csv --out $O --parallel 4 --depth 60 --min-frs 0.75 --min-alt 5 --max-attempts 3 --passes 3
  n0=$(wc -l < $O/bridge2_run_manifest.csv); $P prod/bridge2_gate.py $O --plan; n1=$(wc -l < $O/bridge2_run_manifest.csv)
  [ "$n0" = "$n1" ] && break
done
$P prod/bridge2_gate.py $O
echo BRIDGE2_FINISHED $(date)
