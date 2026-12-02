#!/usr/bin/env bash
set -euo pipefail
if (($# != 2)); then printf 'Usage: %s PANEL_OUTPUT FIGURE_OUTPUT\n' "$0" >&2; exit 2; fi
panels=$(realpath -e "$1"); out=$(realpath -m "$2")
cd -- "$(dirname -- "$0")/.."
"${SV_COMPOSE_PYTHON:-/usr/bin/python3}" publication/scripts/compose.py publication/scripts/panel_registry.tsv "$panels" "$out"
