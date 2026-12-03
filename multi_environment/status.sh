#!/usr/bin/env bash
set -euo pipefail
out=${1:?Pass output directory}
if [[ ! -f "$out/denominators.json" ]]; then
    printf 'Waiting for input validation and structural Gram preparation\n'
else
    total=$(python3 -c 'import json,sys; print(json.load(open(sys.argv[1]))["environments"])' "$out/denominators.json")
    done_count=$(find "$out" -maxdepth 1 -name 'bio*.json' -o -name 'wind*.json' -o -name 'srad*.json' -o -name 'vapr*.json' -o -name 'elev.json' | wc -l)
    printf 'Verified environment shards %d/%d (%d%%); remaining %d\n' "$done_count" "$total" "$((100*done_count/total))" "$((total-done_count))"
fi
if [[ -f "$out/worker.log" ]]; then tail -10 "$out/worker.log"; fi
