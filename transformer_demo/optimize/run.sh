#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")/.."
[[ "$(hostname -s)" == danding--Workstation ]] || { printf 'Development workstation required\n' >&2; exit 64; }
mkdir -p optimize/{logs,checkpoints,results,private,reports}
chmod 700 optimize/private
source scripts/runtime.sh
export OMP_NUM_THREADS=33 MKL_NUM_THREADS=33 MKL_DYNAMIC=FALSE OPENBLAS_NUM_THREADS=4 OMP_WAIT_POLICY=PASSIVE KMP_BLOCKTIME=0
one_worker() {
    local label=$1 cpus=$2
    bash scripts/retry_stage.sh "${label}_smoke" taskset -c "$cpus" nice -n 5 "$PY" -m optimize.train "$label" --smoke
    bash scripts/retry_stage.sh "$label" taskset -c "$cpus" nice -n 5 "$PY" -m optimize.train "$label"
}
if [[ ${1:-} == --worker ]]; then
    exec 9>optimize/private/work.lock
    flock -n 9
    one_worker small 0-21,44-54 >> optimize/logs/small.log 2>&1 &
    small=$!
    one_worker large 22-43,66-76 >> optimize/logs/large.log 2>&1 &
    large=$!
    rc=0
    wait "$small" || rc=$?
    wait "$large" || rc=$?
    ((rc==0)) || exit "$rc"
    bash scripts/retry_stage.sh evaluation taskset -c 0-43,44-54,66-76 nice -n 5 "$PY" -m optimize.evaluate
    bash optimize/build_report.sh
    exit
fi
exec 9>optimize/private/launch.lock
flock -n 9
if [[ -f optimize/logs/worker.pid ]] && kill -0 "$(cat optimize/logs/worker.pid)" 2>/dev/null; then
    printf 'Optimization is already running\n'
    exit 0
fi
setsid nohup bash optimize/run.sh --worker 9>&- >> optimize/logs/run.log 2>&1 < /dev/null &
printf '%s\n' "$!" > optimize/logs/worker.pid
if ! tmux has-session -t chickensv-opt 2>/dev/null; then
    tmux new-session -d -s chickensv-opt -c "$PWD" 'tail -n 12 -F optimize/logs/{run,small,large}.log'
fi
printf 'Optimization worker PID %s, dashboard chickensv-opt\n' "$!"
