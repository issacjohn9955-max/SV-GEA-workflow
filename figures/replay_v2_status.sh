#!/usr/bin/env bash
set -euo pipefail
out=${1:?Provide replay directory}
done_count=0
for n in {1..5}; do
    if [[ -s "$out/fig$n/render_receipt.json" ]]; then state=complete; ((done_count+=1))
    elif [[ -f "$out/worker.log" ]] && rg -q "FAILED Fig\.$n$" "$out/worker.log"; then state=failed
    elif [[ -f "$out/worker.log" ]] && rg -q "Fig\.$n attempt" "$out/worker.log"; then state=running
    else state=pending; fi
    printf 'Fig. %s %s\n' "$n" "$state"
done
printf 'Total %s/5 figures (%s%%)\n' "$done_count" "$((20*done_count))"
