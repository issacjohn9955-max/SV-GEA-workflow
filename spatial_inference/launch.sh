#!/usr/bin/env bash
set -euo pipefail
if (( $# < 4 )); then
    printf 'Usage: %s study|fixed_climate prepared_inputs run_root phase [options]\n' "$0" >&2
    exit 64
fi
script=$1
inputs=$(realpath "$2")
root=$(realpath -m "$3")
phase=$4
shift 4
case "$script" in study|fixed_climate) ;; *) exit 64 ;; esac
if [[ ! "$phase" =~ ^[a-zA-Z0-9_-]+$ ]] || [[ ! -f "$inputs/complete.json" ]]; then exit 65; fi
source_dir=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$root"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 TZ=Asia/Shanghai
setsid nohup "$source_dir/../genotype_imputation/retry_logged.sh" "$root/$phase.log" \
    "$(command -v python3)" -u "$source_dir/$script.py" --inputs "$inputs" --output "$root/$phase" \
    "$@" </dev/null >/dev/null 2>&1 &
printf '%s\n' "$!" > "$root/$phase.pid"
printf '[%s] %s PID %s\n' "$(date -Is)" "$phase" "$!"
