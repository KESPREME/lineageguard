#!/bin/bash
# Bridge run + automatic gate. Resumable: re-running skips finished samples.
cd /workspace/tg
P=/workspace/tg/mamba/envs/tg/bin/python
$P run_batch.py --manifest prod/bridge_manifest.csv --out /workspace/tg/bridge100 --parallel 4 --depth 60 --max-attempts 3 --passes 3
$P prod/bridge_gate.py /workspace/tg/bridge100 > /workspace/tg/bridge100/gate_stdout.txt 2>&1
echo BRIDGE_FINISHED $(date)
