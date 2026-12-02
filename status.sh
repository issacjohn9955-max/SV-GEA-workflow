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
figures = root / 'main_figures'
if figures.is_dir():
    settings = json.loads((root / 'prepared/settings.json').read_text())
    numbers = (1, 2, 3, 4) if settings['panel_id'].endswith('_chr1_10mb_20261202') else (1, 2)
    mode = (root / 'figure_status').read_text().strip() if (root / 'figure_status').is_file() else ''
    complete = 0
    items = []
    for number in numbers:
        name = f'fig{number}'
        if (figures / name / 'render_receipt.json').is_file():
            complete += 1
            state = 'complete'
        elif any(figures.glob(f'.{name}-*')):
            state = 'rendering' if mode == 'running' else 'incomplete'
        else:
            state = 'pending'
        items.append(f'Fig. {number} {state}')
    print(f"Main figures: {complete}/{len(numbers)} ({100*complete/len(numbers):.0f}%) | " + ", ".join(items))

PY
if [[ -f "$out/figure_status" ]]; then
    printf 'Figures: %s\n' "$(cat "$out/figure_status")"
fi
if [[ -f "$out/worker.log" ]]; then tail -8 "$out/worker.log"; fi
