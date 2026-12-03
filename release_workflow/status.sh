#!/usr/bin/env bash
set -euo pipefail
job=${1:?Pass stage directory}
if [[ -f "$job/tasks.json" ]]; then
    python3 - "$job" <<'PY'
import json,sys
from pathlib import Path
root=Path(sys.argv[1])
tasks=json.loads((root/"tasks.json").read_text())
done=sum((root/chrom/f"{env}.tsv.json").exists()
        for chrom in tasks["chromosomes"] for env in tasks["environments"])
total=tasks["jobs"]
print(f"{done}/{total} shards complete ({done/total:.0%}); {total-done} outstanding")
for chrom in tasks["chromosomes"]:
    n=sum((root/chrom/f"{env}.tsv.json").exists() for env in tasks["environments"])
    print(f"Chr {chrom:>2}  {n:>2}/{len(tasks['environments'])}")
PY
elif [[ -e "$job/complete.json" ]]; then
    printf '100%% · stage receipt present\n'
else
    printf 'Setup or processing; waiting for stage receipt\n'
fi
[[ ! -f "$job/worker.log" ]] || tail -8 "$job/worker.log"
