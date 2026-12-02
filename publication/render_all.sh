#!/usr/bin/env bash
set -euo pipefail
if (($# != 3)); then printf 'Usage: %s RUN EXTENSION OUTPUT\n' "$0" >&2; exit 2; fi
work=$(cd -- "$(dirname -- "$0")" && pwd)
"$work/render_panels.sh" "$1" "$2" "$3/panels"
"$work/compose_figures.sh" "$3/panels" "$3/main"
"$work/render_atlas.sh" "$3/panels/map_key.tsv" "$3/atlas"
