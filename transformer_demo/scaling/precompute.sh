#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")/.."
source scripts/runtime.sh
export OMP_WAIT_POLICY=PASSIVE KMP_BLOCKTIME=0
bash scripts/retry_stage.sh historical-replay taskset -c 0-10 nice -n 10 "$PY" -m scaling.evaluate --stage baseline --threads 8
for ((tick=0;tick<360;tick++)); do
    if [[ -s scaling/results/medium_train.json ]]; then
        bash scripts/retry_stage.sh medium-replay taskset -c 0-21,44-54 nice -n 5 "$PY" -m scaling.evaluate --stage medium --threads 20
        exit
    fi
    if ! kill -0 "$(cat scaling/logs/scaling.pid)" 2>/dev/null; then exit 1; fi
    if ((tick % 4==0)); then
        printf '[%s] Waiting for medium checkpoint\n' "$(date -Is)"
    fi
    sleep 15
done
exit 1
