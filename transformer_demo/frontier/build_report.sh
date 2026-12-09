#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")/.."
source scripts/runtime.sh
export PYTHONPATH="$PWD/private/report-deps:$PYTHONPATH"
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
"$PY" -m frontier.report
