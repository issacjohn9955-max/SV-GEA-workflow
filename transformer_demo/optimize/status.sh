#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
for scale in small large; do
    printf '%s: ' "$scale"
    if test -s "results/${scale}_training.json"; then printf 'training complete\n'
    else awk '/ step /{s=$0} END{print s}' "logs/$scale.log"; fi
done
for output in results/metrics.tsv ChickenSV_Transformer_Optimization_CN.pdf; do
    if test -s "$output"; then printf '%s complete\n' "$output"; else printf '%s pending\n' "$output"; fi
done
tail -n 3 logs/run.log
