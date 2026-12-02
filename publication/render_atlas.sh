#!/usr/bin/env bash
set -euo pipefail
if (($# != 2)); then printf 'Usage: %s MAP_KEY.tsv OUTPUT\n' "$0" >&2; exit 2; fi
key=$(realpath -e "$1"); out=$(realpath -m "$2")
cd -- "$(dirname -- "$0")/.."
"${SV_RSCRIPT:-Rscript}" publication/scripts/labeled_atlas.R "$key" "$out"
