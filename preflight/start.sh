#!/usr/bin/env bash
set -euo pipefail
root=$(cd -- "$(dirname -- "$0")" && pwd)
if [[ ${1:-} == --worker ]]; then
    out=$2
    shift 2
    exec 9>"$out/background.lock"
    flock -n 9 || exit 0
    module=check_panel.py
    if [[ ${SV_PANEL_TASK:-check} == assemble ]]; then module=assemble_panel.py; fi
    max_attempts=3
    interval=60
    timeout_s=21600
    for ((try=1; try<=max_attempts; try++)); do
        printf '[%s] Attempt %d/%d\n' "$(date -Iseconds)" "$try" "$max_attempts"
        if timeout --kill-after=60 "$timeout_s" "${SV_PYTHON:-python3}" "$root/$module" --out "$out" "$@"; then
            exit 0
        fi
        printf '[%s] Attempt failed\n' "$(date -Iseconds)"
        if ((try<max_attempts)); then sleep "$interval"; fi
    done
    exit 1
fi
if (($#<1)); then printf 'Usage: bash preflight/start.sh OUTPUT --metadata FILE --joint FILE [--bcftools PROGRAM]\n' >&2; exit 2; fi
out=$(realpath -m -- "$1")
shift
mkdir -p -- "$out"
setsid nohup bash "$root/start.sh" --worker "$out" "$@" </dev/null >>"$out/worker.log" 2>&1 &
if command -v tmux >/dev/null && command -v watch >/dev/null; then
    socket="sv_panel_$(printf '%s' "$out" | sha256sum | cut -c1-10)"
    printf -v monitor 'watch -n 8 -t bash %q %q' "$root/status.sh" "$out"
    tmux -L "$socket" new-session -d -s monitor "$monitor" 2>/dev/null || tmux -L "$socket" has-session -t monitor
    printf 'Monitor: tmux -L %s attach -t monitor\n' "$socket"
fi
printf 'Log: %s/worker.log\n' "$out"
