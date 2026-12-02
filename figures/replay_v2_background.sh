#!/usr/bin/env bash
# Run the five release renderers one at a time, with a read-only tmux log.
set -euo pipefail
out=${1:?Pass the replay directory}
mkdir -p "$out"
out=$(realpath "$out")
entry=$(cd "$(dirname "$0")" && pwd)
if [[ ${2:-} != worker ]]; then
    setsid -f nohup bash "$0" "$out" worker </dev/null >>"$out/worker.log" 2>&1
    tmux new-session -d -s "replay-$(basename "$out")" 'tail -F -- "$1"' tail "$out/worker.log"
    exit
fi
exec 9>"$out/replay.lock"
flock -n 9
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
max_try=3
for number in 1 2 3 4 5; do
    for ((retry=1; retry<=max_try; retry++)); do
        printf '%s Fig.%s attempt %s/%s\n' "$(date -Is)" "$number" "$retry" "$max_try"
        if timeout 10800 "${SV_PYTHON:-python3}" "$entry/render_main.py" --figures "$number" --out "$out" &&
            [[ -s "$out/fig$number/render_receipt.json" ]]; then
            printf '%s %s/5 complete Fig.%s\n' "$(date -Is)" "$number" "$number"
            break
        fi
        if ((retry == max_try)); then printf '%s FAILED Fig.%s\n' "$(date -Is)" "$number"; exit 1; fi
        sleep 15
    done
done
printf '%s COMPLETE\n' "$(date -Is)"
