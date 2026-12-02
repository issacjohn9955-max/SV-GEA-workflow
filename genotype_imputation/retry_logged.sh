#!/usr/bin/env bash
set -uo pipefail
log_file=$1
shift
max_try=3
delay=15
export TZ=Asia/Shanghai
exec 9>"$log_file.lock"
flock -n 9 || exit 76
exec >>"$log_file" 2>&1
for ((attempt=1; attempt<=max_try; attempt++)); do
    printf '[%s] Attempt %d/%d\n' "$(date -Is)" "$attempt" "$max_try"
    /usr/bin/time -v timeout 10800 "$@" 2>&1 |
        while IFS= read -r line; do printf "[%(%Y-%m-%dT%H:%M:%S%z)T] %s\n" -1 "$line"; done
    result=${PIPESTATUS[0]}
    if ((result == 0)); then
        printf '[%s] Completed\n' "$(date -Is)"
        exit 0
    fi
    printf '[%s] Attempt failed, exit %d\n' "$(date -Is)" "$result"
    if ((attempt < max_try)); then sleep "$delay"; fi
done
exit "$result"
