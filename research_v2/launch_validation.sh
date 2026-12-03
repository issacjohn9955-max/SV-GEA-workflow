#!/usr/bin/env bash
set -euo pipefail
if (($# != 4)); then
    printf 'Usage: %s CALLS DIAGNOSTIC_INPUTS PCA_MARKERS OUTPUT_ROOT\n' "$0" >&2
    exit 2
fi
root=$(cd -- "$(dirname -- "$0")/.." && pwd)
calls=$(realpath -e "$1")
design=$(realpath -e "$2")
markers=$(realpath -e "$3")
out=$(realpath -m "$4")
mkdir -p "$out"/{screen,holdout}
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
for phase in screen holdout; do
    if [[ $phase == screen ]]; then
        seed=317906 marker_seed=784732 reps=48 workers=${SV_SCREEN_WORKERS:-8}
    else
        seed=879119 marker_seed=470011 reps=144 workers=${SV_HOLDOUT_WORKERS:-16}
    fi
    setsid nohup bash "$root/genotype_imputation/retry_logged.sh" "$out/$phase.log" \
        "${SV_PYTHON:-python3}" "$root/research_v2/validation.py" --calls "$calls" --design "$design" \
        --markers "$markers" --output "$out/$phase" --seed "$seed" --marker-seed "$marker_seed" \
        --reps "$reps" --workers "$workers" </dev/null >/dev/null 2>&1 &
done
if command -v tmux >/dev/null && command -v watch >/dev/null; then
    label="svv2_$(printf '%s' "$out" | sha256sum | cut -c1-12)"
    printf -v monitor 'watch -n 8 -t bash %q %q' "$root/research_v2/status.sh" "$out"
    tmux -L "$label" new-session -d -s monitor "$monitor" 2>/dev/null ||
        tmux -L "$label" has-session -t monitor
    printf 'Monitor: tmux -L %s attach -t monitor\n' "$label"
fi
