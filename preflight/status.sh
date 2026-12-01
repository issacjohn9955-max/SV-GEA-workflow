#!/usr/bin/env bash
set -euo pipefail
out=$1
python3 - "$out" <<'PY'
import json
import sys
from pathlib import Path
path=Path(sys.argv[1])/'progress.json'
if path.is_file():
    a=json.loads(path.read_text())
    n,k=a['finished'],a['total']
    print(f'{a["status"]} | {n}/{k} {a.get("unit","source files")} ({100*n/k:.0f}%)')
else:
    print('waiting for header check')
PY
if [[ -f "$out/worker.log" ]]; then tail -7 "$out/worker.log"; fi
