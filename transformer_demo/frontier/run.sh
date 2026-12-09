#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")/.."
host=$(hostname -s)
if [[ "${host,,}" == *master* || "$host" != "${CHICKENSV_RESEARCH_HOST:-danding--Workstation}" ]]; then
    printf 'Verified research host required\n' >&2
    exit 64
fi
export CHICKENSV_FRONTIER_RUN="$(realpath -m "${CHICKENSV_FRONTIER_RUN:-$PWD/frontier}")"
work="$CHICKENSV_FRONTIER_RUN"
mkdir -p "$work"/{logs,checkpoints,results,private,reports}
chmod 700 "$work/private"
source scripts/runtime.sh
export OMP_NUM_THREADS=22 MKL_NUM_THREADS=22 MKL_DYNAMIC=FALSE OPENBLAS_NUM_THREADS=4 OMP_WAIT_POLICY=PASSIVE KMP_BLOCKTIME=0
one() {
    local size=$1 cpus=$2
    local -a prefix=()
    [[ -z $cpus ]] || prefix=(taskset -c "$cpus")
    bash scripts/retry_stage.sh "${size}_smoke" "${prefix[@]}" nice -n 5 "$PY" -m frontier.train "$size" --smoke
    bash scripts/retry_stage.sh "$size" "${prefix[@]}" nice -n 5 "$PY" -m frontier.train "$size"
}
if [[ ${1:-} == --worker ]]; then
    exec 9>"$work/private/run.lock"
    flock -n 9
    if [[ $host == danding--Workstation ]]; then
        one small 0-10,44-54 >> "$work/logs/small.log" 2>&1 &
        a=$!
        one large 11-21,55-65 >> "$work/logs/large.log" 2>&1 &
        b=$!
        one wide 22-32,66-76 >> "$work/logs/wide.log" 2>&1 &
        c=$!
        rc=0
        wait "$a" || rc=$?
        if ((rc==0)); then
            bash scripts/retry_stage.sh loco-pilot taskset -c 0-10,44-54 nice -n 5 "$PY" -m frontier.gea >> "$work/logs/gea.log" 2>&1 &
            g=$!
        fi
        wait "$b" || rc=$?
        wait "$c" || rc=$?
        ((rc==0)) || exit "$rc"
    else
        for size in small large wide; do one "$size" "" >> "$work/logs/$size.log" 2>&1; done
    fi
    bash scripts/retry_stage.sh scaling-readout nice -n 5 "$PY" -m frontier.evaluate
    if [[ -n ${g:-} ]]; then wait "$g"; else bash scripts/retry_stage.sh loco-pilot "$PY" -m frontier.gea >> "$work/logs/gea.log" 2>&1; fi
    if [[ ! -s "$work/results/spatial_fill_audit.json" ]]; then
        bash scripts/retry_stage.sh spatial-fill "$PY" -m frontier.spatial
    fi
    if [[ ! -s "$work/results/gea_fold1_audit.json" ]]; then
        bash scripts/retry_stage.sh loco-missingness "$PY" -m frontier.gea --fold 1 >> "$work/logs/gea_fold1.log" 2>&1
    fi
    bash frontier/build_report.sh
    exit
fi
exec 9>"$work/private/launch.lock"
flock -n 9
if [[ -f "$work/logs/worker.pid" ]] && kill -0 "$(cat "$work/logs/worker.pid")" 2>/dev/null; then
    printf 'Already running\n'
    exit 0
fi
setsid nohup bash frontier/run.sh --worker 9>&- >> "$work/logs/run.log" 2>&1 < /dev/null &
printf '%s\n' "$!" > "$work/logs/worker.pid"
session="${CHICKENSV_FRONTIER_TMUX:-chickensv-frontier}"
if command -v tmux >/dev/null && ! tmux has-session -t "$session" 2>/dev/null; then
    tmux new-session -d -s "$session" -c "$work" 'tail -n 12 -F logs/{run,small,large,wide,gea}.log'
fi
printf 'Worker PID %s · %s\n' "$!" "$work"
