#!/usr/bin/env bash
set -euo pipefail
out=${1:?Provide the download directory}
tot=0
for item in GSE255760_RAW.tar:5693440 GSE255760_series_matrix.txt.gz:2338; do
    filename=${item%:*}
    size=${item##*:}
    pending=$out/$filename.partial
    if [[ -f "$out/$filename" ]]; then
        got=$(stat -c %s "$out/$filename")
        state=complete
    elif [[ -f "$pending" ]]; then
        got=$(stat -c %s "$pending")
        state=transferring
    else
        got=0
        state=pending
    fi
    ((tot+=got)) || true
    printf '%s %s %d%% (%d/%d bytes)\n' "$filename" "$state" "$((100*got/size))" "$got" "$size"
done
printf 'Total %d%% (%d/%d bytes)\n' "$((100*tot/5695778))" "$tot" 5695778
