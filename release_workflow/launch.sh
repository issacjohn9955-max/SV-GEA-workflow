#!/usr/bin/env bash
set -euo pipefail
root=$(cd -- "$(dirname -- "$0")/.." && pwd)
stage=${1:?Pass a stage name}
name=$stage
out=
previous=
for arg in "$@"; do
    if [[ $previous == --out ]]; then out=$arg; fi
    if [[ $previous == --stage-name ]]; then name=$arg; fi
    if [[ $arg == --dry-run ]]; then
        exec "${SV_PYTHON:-python3}" "$root/release_workflow/main.py" "$@"
    fi
    previous=$arg
done
: "${out:?Pass --out DIRECTORY}"
if [[ $stage == preflight ]]; then
    exec "${SV_PYTHON:-python3}" "$root/release_workflow/main.py" "$@"
fi
# Policy and input checks are repeated before any writes by the actual entry.
if [[ " $* " == *' --mode production '* ]]; then
    check=$("${SV_PYTHON:-python3}" "$root/release_workflow/main.py" "$@" --dry-run)
    printf '%s' "$check" | "${SV_PYTHON:-python3}" -c 'import json,sys; r=json.load(sys.stdin); sys.exit(0 if r["identity"]["production_authorization"]=="authorized_exploratory" else "Production is blocked")'
fi
job=$(realpath -m -- "$out")/"$name"
mkdir -p -- "$job"
setsid nohup bash "$root/genotype_imputation/retry_logged.sh" "$job/worker.log" \
    "${SV_PYTHON:-python3}" "$root/release_workflow/main.py" "$@" </dev/null >/dev/null 2>&1 &
if command -v tmux >/dev/null && command -v watch >/dev/null; then
    socket="svrelease_$(printf %s "$job" | sha256sum | cut -c1-12)"
    printf -v monitor 'watch -n 8 -t bash %q %q' "$root/release_workflow/status.sh" "$job"
    tmux -L "$socket" new-session -d -s monitor "$monitor" 2>/dev/null ||
        tmux -L "$socket" has-session -t monitor
    printf 'tmux -L %s attach -t monitor\n' "$socket"
fi
printf 'Log %s/worker.log\n' "$job"
