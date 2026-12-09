#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")/.."
[[ "$(hostname -s)" == danding--Workstation ]]
source scripts/runtime.sh
size=$1
case "$size" in
    small) prerequisite=gea_fold1_audit.json; cores=0-10,44-54 ;;
    large) prerequisite=spatial_fill_audit.json; cores=11-21,55-65 ;;
    *) exit 64 ;;
esac
for ((n=0;n<450;n++)); do
    if [[ -s "frontier/results/$prerequisite" && -s "frontier/results/${size}_training.json" ]]; then
        bash scripts/retry_stage.sh "${size}_readout" taskset -c "$cores" nice -n 5 "$PY" -m frontier.evaluate --stage "$size"
        exit
    fi
    if ((n%4==0)); then printf '[%s] Waiting for %s CPU slot\n' "$(date -Is)" "$size"; fi
    sleep 15
done
exit 1
