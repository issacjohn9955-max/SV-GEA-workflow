#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")/.."
[[ "$(hostname -s)" == danding--Workstation ]]
source scripts/runtime.sh
for ((try=0;try<480;try++)); do
    if [[ -s frontier/results/large_training.json ]]; then
        bash scripts/retry_stage.sh spatial-fill taskset -c 11-21,55-65 nice -n 5 "$PY" -m frontier.spatial
        exit
    fi
    if ((try%4==0)); then printf '[%s] Waiting for large CPU slot\n' "$(date -Is)"; fi
    sleep 15
done
exit 1
