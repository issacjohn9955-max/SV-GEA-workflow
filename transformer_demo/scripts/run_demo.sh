#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")/.."
host=$(hostname -s)
if [[ "${host,,}" == *master* || "$host" != "${CHICKENSV_DEV_HOST:-danding--Workstation}" ]]; then
    printf 'Unverified or Master host: %s\n' "$host" >&2
    exit 64
fi
if [[ ${1:-} == --worker ]]; then
    bash scripts/retry_stage.sh data bash scripts/prepare.sh
    bash scripts/retry_stage.sh training bash scripts/train_models.sh
    bash scripts/retry_stage.sh evaluation bash scripts/evaluate.sh
    bash scripts/render_figures.sh
    bash scripts/build_report.sh
    source scripts/runtime.sh
    "$PY" scripts/index_release.py
    bash scripts/verify_release.sh
    exit
fi
mkdir -p logs private
chmod 700 private
exec 9>private/demo-launch.lock
flock -n 9
if [[ -f logs/demo.pid ]] && kill -0 "$(cat logs/demo.pid)" 2>/dev/null; then
    printf 'The detached Demo is already running. Use scripts/status.sh.\n'
    exit
fi
setsid nohup bash scripts/run_demo.sh --worker 9>&- >> logs/demo.log 2>&1 < /dev/null &
printf '%s\n' "$!" > logs/demo.pid
if command -v tmux >/dev/null && ! tmux has-session -t chickensv-demo 2>/dev/null; then
    tmux new-session -d -s chickensv-demo -c "$PWD" 'tail -n 30 -F logs/demo.log'
fi
printf 'Detached worker %s · bash scripts/status.sh\n' "$!"
