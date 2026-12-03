#!/usr/bin/env bash
set -euo pipefail
if (( $# < 3 )); then
    printf 'Usage: %s prepare|scan|validate|expanded run_root phase [options]\n' "$0" >&2
    exit 64
fi
program=$1
root=$(realpath -m "$2")
phase=$3
shift 3
case "$program" in prepare|scan|validate|expanded) ;; *) exit 64 ;; esac
[[ "$phase" =~ ^[A-Za-z0-9_-]+$ ]] || exit 64
here=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$root"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 TZ=Asia/Shanghai
setsid nohup "$here/../genotype_imputation/retry_logged.sh" "$root/$phase.log" \
    "$(command -v python3)" -u "$here/$program.py" --out "$root/$phase" \
    "$@" </dev/null >/dev/null 2>&1 &
printf '%s\n' "$!" > "$root/$phase.pid"
printf '[%s] %s PID %s\n' "$(date -Is)" "$phase" "$!"
