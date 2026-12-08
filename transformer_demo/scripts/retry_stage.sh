#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")/.."
stage=$1
shift
MAX_TRY=3
RETRY_SECONDS=15
for ((attempt=1; attempt<=MAX_TRY; attempt++)); do
    printf '[%s] %s attempt %d/%d\n' "$(date -Is)" "$stage" "$attempt" "$MAX_TRY"
    if timeout 21600 "$@"; then
        printf '[%s] %s complete\n' "$(date -Is)" "$stage"
        exit 0
    fi
    ((attempt==MAX_TRY)) || sleep "$RETRY_SECONDS"
done
exit 1
