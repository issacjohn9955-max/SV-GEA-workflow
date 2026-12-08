#!/usr/bin/env bash
# Source from the module root.
set -euo pipefail
export OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=6 MKL_NUM_THREADS=6 PYTHONUNBUFFERED=1
export PYTHONPATH="$PWD/private/deps${PYTHONPATH:+:$PYTHONPATH}"
if [[ -z ${CHICKENSV_PYTHON:-} && -x /data/shine_work/miniconda3/bin/python ]]; then
    CHICKENSV_PYTHON=/data/shine_work/miniconda3/bin/python
    export PATH="/data/shine_work/miniconda3/bin:$PATH"
fi
PY="${CHICKENSV_PYTHON:-python3}"
