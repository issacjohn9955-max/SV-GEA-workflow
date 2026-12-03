#!/usr/bin/env bash
set -euo pipefail
root=$(cd -- "$(dirname -- "$0")/.." && pwd)
out=
previous=
for arg in "$@"; do
    if [[ $previous == --out ]]; then out=$arg; break; fi
    previous=$arg
done
: "${out:?Pass --out DIRECTORY}"
out=$(realpath -m "$out")
# Validate inputs and policy before any detached job is started.
if [[ " $* " == *' --dry-run '* ]]; then
    exec "${SV_PYTHON:-python3}" "$root/multi_environment/run.py" "$@"
fi
"${SV_PYTHON:-python3}" "$root/multi_environment/run.py" "$@" --dry-run >/dev/null
mkdir -p "$out"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
setsid nohup bash "$root/genotype_imputation/retry_logged.sh" "$out/worker.log" \
    "${SV_PYTHON:-python3}" "$root/multi_environment/run.py" "$@" </dev/null >/dev/null 2>&1 &
if command -v tmux >/dev/null && command -v watch >/dev/null; then
    socket="sv_multi_$(printf %s "$out" | sha256sum | cut -c1-12)"
    printf -v monitor 'watch -n 8 -t bash %q %q' "$root/multi_environment/status.sh" "$out"
    tmux -L "$socket" new-session -d -s monitor "$monitor" 2>/dev/null ||
        tmux -L "$socket" has-session -t monitor
    printf 'tmux -L %s attach -t monitor\n' "$socket"
fi
