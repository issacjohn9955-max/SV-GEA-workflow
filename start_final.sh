#!/usr/bin/env bash
set -euo pipefail
if (($# != 1)); then printf 'Usage: bash start_final.sh OUTPUT_DIRECTORY\n' >&2; exit 2; fi
root=$(cd -- "$(dirname -- "$0")" && pwd)
if [[ ${SV_PREPARE_ONLY:-0} != 1 ]]; then
    printf '%s\n' 'Full-panel fitting is blocked. Run python deployment/preflight.py --mode production for readiness diagnostics.' >&2
    exit 2
fi
"${SV_PYTHON:-python3}" "$root/tests/verify_final_panel.py" "$root/final_panel/run.json" --bcftools "${SV_BCFTOOLS:-bcftools}"
exec bash "$root/start.sh" "$root/final_panel/run.json" "$1"
