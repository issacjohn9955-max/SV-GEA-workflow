#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
for scale in medium large; do
    if [[ -s results/${scale}_train.json ]]; then
        printf '%s: training complete\n' "$scale"
    else
        printf '%s: ' "$scale"
        rg 'step [0-9]+/' "logs/$scale.log" | tail -n 1 || true
    fi
done
for entry in "Evaluation:results/metrics.tsv" "Report:ChickenSV_Transformer_Scaling_Report_CN.pdf"; do
    label=${entry%%:*}
    file=${entry#*:}
    if test -s "$file"; then printf '%s complete\n' "$label"; else printf '%s pending\n' "$label"; fi
done
tail -n 3 logs/run.log
