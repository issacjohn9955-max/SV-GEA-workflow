#!/usr/bin/env bash
set -euo pipefail
cd -- "${CHICKENSV_FRONTIER_RUN:-$(dirname -- "$0")}"
for size in small large wide; do
    printf '%s: ' "$size"
    if [[ -s results/${size}_training.json ]]; then
        printf 'training complete\n'
    else
        awk '/ step /{s=$0} END{print s}' "logs/$size.log"
    fi
done
for file in gea_audit.json evaluation_audit.json; do
    if [[ -s results/$file ]]; then printf '%s complete\n' "$file"; else printf '%s pending\n' "$file"; fi
done
tail -n 3 logs/run.log
