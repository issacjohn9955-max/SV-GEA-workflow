#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")/.."
BASE_PYTHON=${BASE_PYTHON:-python3}
MAX_TRY=4
RETRY_SECONDS=15
mkdir -p logs
mkdir -p private/deps
for ((attempt=1; attempt<=MAX_TRY; attempt++)); do
    printf '[%s] PyTorch CPU attempt %d/%d\n' "$(date -Is)" "$attempt" "$MAX_TRY"
    if timeout 10800  "$BASE_PYTHON" -m pip install --target private/deps --resume-retries 15 --retries 8 --timeout 600 --index-url https://download.pytorch.org/whl/cpu 'torch==2.12.1+cpu' &&
       PYTHONPATH=private/deps "$BASE_PYTHON" -c 'import torch; assert torch.__version__ == "2.12.1+cpu"; print(torch.__version__)'; then
        exit 0
    fi
    ((attempt == MAX_TRY)) || sleep "$RETRY_SECONDS"
done
exit 1
