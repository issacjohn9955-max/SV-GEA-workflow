#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")/.."
source scripts/runtime.sh
exec 9>private/training.lock
flock -n 9
host=$(hostname -s)
if [[ "${host,,}" == *master* || "$host" != "${CHICKENSV_DEV_HOST:-danding--Workstation}" ]]; then
    printf 'Unverified or Master host: %s\n' "$host" >&2
    exit 64
fi
"$PY" -m src.training.train main T1 --smoke
for model in T1 B2 T_no_bp; do
    "$PY" -m src.training.train main "$model"
done
for fold in fold0 fold1 fold2; do
    "$PY" -m src.training.train "$fold" T1
done
"$PY" -m src.training.train fold0 B2
"$PY" -m src.training.summarize
