#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")/.."
source scripts/runtime.sh
case "${1:-all}" in
    main)
        "$PY" -m src.evaluation.benchmark main
        "$PY" -m src.evaluation.representation main
        ;;
    spatial)
        "$PY" -m src.evaluation.benchmark fold0
        for fold in fold0 fold1 fold2; do "$PY" -m src.evaluation.representation "$fold"; done
        "$PY" -m src.evaluation.environment
        ;;
    all)
        bash scripts/evaluate.sh main
        bash scripts/evaluate.sh spatial
        ;;
    *) printf 'Expected main, spatial or all\n' >&2; exit 2 ;;
esac
