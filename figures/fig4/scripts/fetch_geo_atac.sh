#!/usr/bin/env bash
set -euo pipefail
out=${1:?Provide a download directory}
mkdir -p "$out"
out=$(realpath "$out")
if [[ ${2:-} != worker ]]; then
    setsid -f nohup bash "$0" "$out" worker </dev/null >>"$out/worker.log" 2>&1
    tmux new-session -d -s "atac-$(basename "$out")" 'tail -F -- "$1"' tail "$out/worker.log"
    exit
fi
exec 9>"$out/worker.lock"
flock -n 9
base=https://ftp.ncbi.nlm.nih.gov/geo/series/GSE255nnn/GSE255760
max_try=5
for item in suppl/GSE255760_RAW.tar:5693440 matrix/GSE255760_series_matrix.txt.gz:2338; do
    path=${item%:*}
    size=${item##*:}
    file="$out/${path##*/}"
    partial="$file.partial"
    for ((attempt=1; attempt<=max_try; attempt++)); do
        stat_path=$partial
        [[ ! -f "$file" ]] || stat_path=$file
        printf '%s %s attempt %s/%s (%s/%s bytes)\n' "$(date -Is)" "${path##*/}" "$attempt" "$max_try" \
            "$(stat -c %s "$stat_path" 2>/dev/null || echo 0)" "$size"
        if [[ -f "$file" && $(stat -c %s "$file") == "$size" ]]; then break; fi
        if [[ -f "$partial" && $(stat -c %s "$partial") -ge "$size" ]]; then
            mv "$partial" "$partial.invalid.$(date +%s)"
        fi
        if timeout 10800 curl --fail --location --silent --show-error -C - -o "$partial" "$base/$path" &&
            [[ $(stat -c %s "$partial") == "$size" ]]; then
            if [[ "$path" == *.gz ]]; then gzip -t "$partial"; else tar -tf "$partial" >/dev/null; fi
            mv "$partial" "$file"
            break
        fi
        if ((attempt < max_try)); then sleep 15; fi
    done
    if [[ ! -f "$file" || $(stat -c %s "$file") != "$size" ]]; then
        printf '%s FAILED %s\n' "$(date -Is)" "$file"; exit 1
    fi
done
(cd "$out" && tar -tf GSE255760_RAW.tar >/dev/null && gzip -t GSE255760_series_matrix.txt.gz &&
    sha256sum GSE255760_RAW.tar GSE255760_series_matrix.txt.gz > SHA256SUMS.tmp &&
    sha256sum -c --quiet SHA256SUMS.tmp && mv SHA256SUMS.tmp SHA256SUMS)
printf '%s COMPLETE\n' "$(date -Is)"
