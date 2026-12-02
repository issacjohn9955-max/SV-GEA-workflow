#!/usr/bin/env bash
set -euo pipefail
out=${1:?Provide a new analysis directory}
mkdir -p "$out"
out=$(realpath "$out")
script_dir=$(cd "$(dirname "$0")" && pwd)
python_bin=${SV_PYTHON:-python3}
if [[ ${2:-} != worker ]]; then
    setsid -f nohup bash "$0" "$out" worker </dev/null >>"$out/worker.log" 2>&1
    tmux new-session -d -s "fig3-pca-$(basename "$out")" 'tail -F -- "$1"' tail "$out/worker.log"
    exit
fi
exec 9>"$out/worker.lock"
flock -n 9
export OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4 MKL_NUM_THREADS=4
max_try=3
for ((retry=1; retry<=max_try; retry++)); do
    printf '%s Attempt %s/%s\n' "$(date -Is)" "$retry" "$max_try"
    if [[ -f "$out/loco_receipt.json" ]] || timeout 10800 "$python_bin" "$script_dir/prepare_loco.py" --out "$out" --bcftools "${SV_BCFTOOLS:-bcftools}"; then
        (cd "$out" && find . -type f \( -name '*.tsv' -o -name '*.json' -o -name '*.json.gz' \) -print0 |
            sort -z | xargs -0 sha256sum > SHA256SUMS.tmp && sha256sum -c --quiet SHA256SUMS.tmp &&
            mv SHA256SUMS.tmp SHA256SUMS)
        printf '%s COMPLETE\n' "$(date -Is)"
        exit
    fi
    if ((retry < max_try)); then sleep 15; fi
done
printf '%s FAILED\n' "$(date -Is)"
exit 1
