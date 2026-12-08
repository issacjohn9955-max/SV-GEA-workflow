#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")/.."
source scripts/runtime.sh
mkdir -p private/report-deps
bash scripts/retry_stage.sh report-dependencies "$PY" -m pip install --target private/report-deps --resume-retries 12 --retries 8 --timeout 600 'weasyprint==68.1'
PYTHONPATH="$PWD/private/report-deps:$PYTHONPATH" "$PY" -m weasyprint --info
