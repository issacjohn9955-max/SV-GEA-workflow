#!/usr/bin/env bash
set -euo pipefail
base=${1:?Specify the validation run directory}
for spec in screen:48 holdout:144; do
    phase=${spec%:*}
    expected=${spec#*:}
    count=$(find "$base/$phase" -maxdepth 1 -name 'rep_*.tsv' -type f | wc -l)
    state='in progress'
    if [[ -f $base/$phase/denominators.json ]]; then state='complete'
    elif [[ ! -e $base/$phase/settings.json ]]; then state='pending'; fi
    printf '%-12s %-12s %d/%d (%d%%)\n' "$phase" "$state" "$count" "$expected" "$((count*100/expected))"
done
if [[ -f $base/audit/raw_summary.json ]]; then printf 'audit        complete\n'
else printf 'audit        pending or running\n'; fi
for phase in audit screen holdout; do
    if [[ -f $base/$phase.log ]]; then
        printf '\n%s log\n' "$phase"
        tail -n 3 "$base/$phase.log"
    fi
done
