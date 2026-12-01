#!/usr/bin/env bash
set -euo pipefail
out=$1
python3 - "$out" <<'PY'
import json
from pathlib import Path
import sys
root=Path(sys.argv[1])
status=root/'progress.json'
if status.exists():
    state=json.loads(status.read_text())
    n=len(state['completed'])
    stage=state['stage'] or ('inputs ready for models' if state['status']=='prepared' else 'all stages')
    print(f"{state['status']} | {n}/{state['total']} ({100*n/state['total']:.0f}%) | {stage}")
    print("Completed: "+", ".join(state['completed']))
else:
    print("Not started")
PY
if [[ -f "$out/figure_status" ]]; then
    printf 'Figures: %s\n' "$(cat "$out/figure_status")"
fi
if [[ -f "$out/worker.log" ]]; then tail -8 "$out/worker.log"; fi
