#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")/.."
source scripts/runtime.sh
mkdir -p private/stici-deps
bash scripts/retry_stage.sh stici-dependencies "$PY" -m pip --python /usr/bin/python3 install \
    --target private/stici-deps --resume-retries 12 --retries 7 --timeout 600 \
    'tensorflow-cpu==2.14.1' 'tensorflow-addons==0.23.0' 'datatable==1.1.0' \
    'numpy==1.26.4' 'pandas==2.2.3' 'joblib==1.4.2' 'scikit-learn==1.6.1' 'psutil==6.1.1' tqdm
url=https://raw.githubusercontent.com/shilab/STICI/465658a7eeb503172e214740ef31cfdac05d3d58/STICI_V1.1.py
bash scripts/retry_stage.sh stici-source curl -fLsS --retry 3 --retry-delay 15 --max-time 10800 -C - -o private/stici_official.py "$url"
sha256sum private/stici_official.py
export CUDA_VISIBLE_DEVICES="" TF_NUM_INTRAOP_THREADS=4 TF_NUM_INTEROP_THREADS=2
PYTHONPATH="$PWD/private/stici-deps" /usr/bin/python3 private/stici_official.py --help
"$PY" -m src.evaluation.stici_inputs
PYTHONPATH="$PWD/private/stici-deps" /usr/bin/python3 private/stici_official.py --mode train \
    --ref private/stici_probe/reference.tsv --ref-fcai 1 --tihp 0 --save-dir private/stici_probe/official \
    --co 4 --cs 64 --sites-per-model 64 --epochs 4 --na-heads 4 --embed-dim 48 --val-n-batches 6 \
    --batch-size-per-gpu 24 --random-seed 20261209 --min-mr .05 --max-mr .30 --verbose 2
PYTHONPATH="$PWD/private/stici-deps" /usr/bin/python3 private/stici_official.py --mode impute \
    --ref private/stici_probe/reference.tsv --ref-fcai 1 --target private/stici_probe/test.tsv --target-fcai 1 \
    --save-dir private/stici_probe/official --batch-size-per-gpu 24 --verbose 2
"$PY" -m src.evaluation.stici_inputs --summarize
