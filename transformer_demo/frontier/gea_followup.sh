#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")/.."
[[ "$(hostname -s)" == danding--Workstation ]]
source scripts/runtime.sh
test -s frontier/results/gea_audit.json
bash scripts/retry_stage.sh loco-missingness-followup taskset -c 0-10,44-54 nice -n 5 "$PY" -m frontier.gea --fold 1
