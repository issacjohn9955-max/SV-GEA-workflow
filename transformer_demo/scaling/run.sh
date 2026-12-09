#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")/.."
if [[ "$(hostname -s)" != danding--Workstation ]]; then
    printf 'Expected the verified development host danding--Workstation\n' >&2
    exit 64
fi
mkdir -p scaling/{private,logs,results,reports,figures,checkpoints}
chmod 700 scaling/private
source scripts/runtime.sh
export OMP_NUM_THREADS=33 MKL_NUM_THREADS=33 MKL_DYNAMIC=FALSE OPENBLAS_NUM_THREADS=2 OMP_WAIT_POLICY=PASSIVE KMP_BLOCKTIME=0
run_one() {
    local scale=$1 cpus=$2
    bash scripts/retry_stage.sh "${scale}_smoke" taskset -c "$cpus" nice -n 5 "$PY" -m scaling.train "$scale" --smoke
    bash scripts/retry_stage.sh "$scale" taskset -c "$cpus" nice -n 5 "$PY" -m scaling.train "$scale"
}
case "${1:-}" in
    --worker)
        exec 9>scaling/private/worker.lock
        flock -n 9
        run_one medium 0-21,44-54 >> scaling/logs/medium.log 2>&1 &
        medium_pid=$!
        run_one large 22-43,66-76 >> scaling/logs/large.log 2>&1 &
        large_pid=$!
        rc=0
        wait "$medium_pid" || rc=$?
        wait "$large_pid" || rc=$?
        ((rc==0)) || exit "$rc"
        bash scripts/retry_stage.sh scaling-evaluation taskset -c 0-21,22-43,44-54,66-76 nice -n 5 "$PY" -m scaling.evaluate
        bash scaling/build_report.sh
        ;;
    *)
        exec 9>scaling/private/launch.lock
        flock -n 9
        if [[ -f scaling/logs/scaling.pid ]] && kill -0 "$(cat scaling/logs/scaling.pid)" 2>/dev/null; then
            printf 'Worker already running\n'
            exit
        fi
        setsid nohup bash scaling/run.sh --worker 9>&- >> scaling/logs/run.log 2>&1 < /dev/null &
        printf '%s\n' "$!" > scaling/logs/scaling.pid
        if ! tmux has-session -t chickensv-scaling 2>/dev/null; then
            tmux new-session -d -s chickensv-scaling -c "$PWD" 'tail -n 12 -F scaling/logs/{run,medium,large}.log'
        fi
        printf 'Worker PID %s · tmux attach -t chickensv-scaling\n' "$!"
        ;;
esac
