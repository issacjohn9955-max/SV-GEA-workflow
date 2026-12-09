#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")/.."
[[ "$(hostname -s)" == danding--Workstation ]]
source scripts/runtime.sh
mkdir -p frontier/{logs,private}
if [[ ${1:-} == --worker ]]; then
    exec 9>frontier/private/architecture.lock
    flock -n 9
    bash scripts/retry_stage.sh architecture-fold0 taskset -c 0-21,44-54 nice -n 5 "$PY" -m frontier.architecture 0 > frontier/logs/architecture_fold0.log 2>&1 &
    a=$!
    bash scripts/retry_stage.sh architecture-fold1 taskset -c 22-43,66-76 nice -n 5 "$PY" -m frontier.architecture 1 > frontier/logs/architecture_fold1.log 2>&1 &
    b=$!
    rc=0
    wait "$a" || rc=$?
    wait "$b" || rc=$?
    exit "$rc"
fi
setsid nohup bash frontier/architecture.sh --worker 9>&- >> frontier/logs/architecture.log 2>&1 < /dev/null &
printf '%s\n' "$!" > frontier/logs/architecture.pid
if ! tmux has-session -t chickensv-architecture 2>/dev/null; then
    tmux new-session -d -s chickensv-architecture -c "$PWD" 'tail -n 12 -F frontier/logs/architecture_fold{0,1}.log'
fi
