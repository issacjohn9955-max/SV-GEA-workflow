#!/usr/bin/env bash
set -euo pipefail
out=${1:?Provide the analysis directory}
log="$out/worker.log"
if [[ ! -f "$log" ]]; then echo 'Analysis has not started'; exit; fi
awk '
    /Attempt/ {last="In progress"}
    /COMPLETE/ {last="Complete"}
    /FAILED/ {last="Failed"}
    $2 ~ /^[0-9]+\/[0-9]+$/ {split($2, a, "/"); stage=$3; holdout=$4; done_count=a[1]; total=a[2]}
    END {
        if (total) printf "%s | %d/%d stages (%.1f%%), %d remaining | last: %s %s\n", last, done_count, total, 100*done_count/total, total-done_count, stage, holdout
        else print last " | awaiting first stage"
    }' "$log"
