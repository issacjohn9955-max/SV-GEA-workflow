#!/usr/bin/env bash
set -euo pipefail
root=$(cd -- "$(dirname -- "$0")" && pwd)
config=$1
out=$2
MAX_TRY=3
RETRY_SECONDS=60
ATTEMPT_TIMEOUT=21600
exec 9>"$out/worker.lock"
if ! flock -n 9; then printf '[%s] Another background worker is active\n' "$(date -Iseconds)"; exit 1; fi
workflow_args=("$config" "$out")
if [[ ${SV_PREPARE_ONLY:-0} == 1 ]]; then workflow_args+=(--prepare-only); fi
render_figures() {
    if [[ ${SV_PREPARE_ONLY:-0} == 1 || ${SV_RENDER_FIGURES:-0} == 0 ]]; then return 0; fi
    local args=(--run "$out" --out "$out/figures" --pc "${SV_FIGURE_PC:-3}")
    if [[ -n ${SV_FIGURE_AUDIT:-} ]]; then args+=(--audit "$SV_FIGURE_AUDIT"); fi
    if [[ -n ${SV_FIGURE_EXTENSIONS:-} ]]; then args+=(--extensions "$SV_FIGURE_EXTENSIONS"); fi
    if [[ -n ${SV_FIGURE_ENVIRONMENT:-} ]]; then args+=(--environment "$SV_FIGURE_ENVIRONMENT"); fi
    if [[ -n ${SV_FIGURE_LABEL:-} ]]; then args+=(--label "$SV_FIGURE_LABEL"); fi
    printf 'running\n' >"$out/figure_status"
    local renderer=( "$root/../figures/render.py" "${args[@]}" )
    case ${SV_RENDER_FIGURES:-0} in
        1) ;;
        main) renderer=( "$root/../figures/render_main.py" --run "$out" --out "$out/main_figures" ) ;;
        *) printf 'SV_RENDER_FIGURES must be 0, 1, or main.\n' >&2; return 2 ;;
    esac
    if timeout --kill-after=60 "$ATTEMPT_TIMEOUT" "$SV_PYTHON" "${renderer[@]}"; then
        printf 'complete\n' >"$out/figure_status"
        return 0
    fi
    printf 'failed\n' >"$out/figure_status"
    return 1
}
if [[ ${SV_PREPARE_ONLY:-0} != 1 && ${SV_RENDER_FIGURES:-0} != 0 ]]; then printf 'pending\n' >"$out/figure_status"; fi
for ((attempt=1; attempt<=MAX_TRY; attempt++)); do
    printf '[%s] START attempt %d/%d\n' "$(date -Iseconds)" "$attempt" "$MAX_TRY"
    if timeout --kill-after=60 "$ATTEMPT_TIMEOUT" "$SV_PYTHON" "$root/workflow.py" "${workflow_args[@]}" && render_figures; then
        printf '[%s] COMPLETE\n' "$(date -Iseconds)"
        exit 0
    fi
    printf '[%s] FAILED attempt %d/%d\n' "$(date -Iseconds)" "$attempt" "$MAX_TRY"
    if ((attempt<MAX_TRY)); then sleep "$RETRY_SECONDS"; fi
done
printf '[%s] FAILED after all attempts\n' "$(date -Iseconds)"
exit 1
