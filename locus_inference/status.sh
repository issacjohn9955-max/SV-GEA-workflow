#!/usr/bin/env bash
set -euo pipefail
root=$1
for phase in inputs scan missing_screen missing_holdout expanded expanded_overlap effect_bias bounds; do
    work="$root/$phase"
    n=0 total=0 ready=0
    case "$phase" in
       inputs) n=$(find "$work" -name 'ploidy.npy' 2>/dev/null | wc -l || true)
               total=1; [[ -f "$work/complete.json" ]] && ready=1 ;;
       scan) n=$(find "$work" -name 'scan_*.npz' 2>/dev/null | wc -l || true)
             total=41; [[ -f "$work/complete.json" ]] && ready=1 ;;
       bounds) n=$(find "$work" -name 'bounds_by_missing.tsv' 2>/dev/null | wc -l || true)
               total=1; [[ "$n" -eq 1 ]] && ready=1 ;;
       *) if [[ -f "$work/settings.json" ]]; then
              total=$(python3 -c 'import json,sys;print(json.load(open(sys.argv[1]))["reps"])' "$work/settings.json")
              n=$(find "$work" -name 'rep_*.tsv' | wc -l)
              [[ -f "$work/results.tsv" && "$n" -eq "$total" ]] && ready=1
           fi ;;
    esac
    if ((ready)); then printf '%-17s 已完成 %d/%d (100%%)\n' "$phase" "$total" "$total"
    elif ((total>0)); then printf '%-17s %d/%d (%d%%)\n' "$phase" "$n" "$total" "$((100*n/total))"
    else printf '%-17s 未开始\n' "$phase"; fi
done
