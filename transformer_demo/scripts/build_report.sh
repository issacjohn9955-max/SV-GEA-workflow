#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")/.."
source scripts/runtime.sh
export PYTHONPATH="$PWD/private/report-deps:$PYTHONPATH"
"$PY" -m src.evaluation.summarize
"$PY" scripts/build_report.py "$@"
