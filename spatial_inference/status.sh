#!/usr/bin/env bash
set -eu
root=$1
for group in screen_v2 holdout expanded_final balanced fixed_climate fixed_climate_confirm fixed_climate_full; do
    directory="$root/$group"
    if [[ ! -f "$directory/settings.json" ]]; then printf '%-12s 未开始\n' "$group"; continue; fi
    expected=$(python3 -c 'import json,sys; print(json.load(open(sys.argv[1]))["reps"])' "$directory/settings.json")
    completed=$(find "$directory" -maxdepth 1 -name 'rep_*.tsv' | wc -l)
    state='进行中'
    if [[ -f "$directory/results.tsv" ]] && [[ "$completed" -eq "$expected" ]]; then state='已完成'; fi
    printf '%-12s %s  %d/%d (%d%%)\n' "$group" "$state" "$completed" "$expected" "$((100*completed/expected))"
done
