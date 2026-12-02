#!/usr/bin/env bash
set -euo pipefail
if (($# < 3 || $# > 4)); then printf 'Usage: %s RUN EXTENSION OUTPUT [FIGURE_ID]\n' "$0" >&2; exit 2; fi
run=$(realpath -e "$1"); extension=$(realpath -e "$2"); out=$(realpath -m "$3")
cd -- "$(dirname -- "$0")/.."
"${SV_RSCRIPT:-Rscript}" publication/scripts/plots.R "$run" "$extension" "$out" "${@:4}"
