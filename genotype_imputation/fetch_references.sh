#!/usr/bin/env bash
set -euo pipefail
export TZ=Asia/Shanghai
cd "$1"
max_try=4
delay=15

fetch() {
    local name=$1 url=$2 check=$3 attempt
    if [[ -s "$name" ]] && "$check" "$name" >/dev/null 2>&1; then return; fi
    for ((attempt=1; attempt<=max_try; attempt++)); do
        printf '[%s] %s, attempt %d/%d\n' "$(date -Is)" "$name" "$attempt" "$max_try"
        if timeout 10800 curl --fail --location --continue-at - --output "$name.partial" "$url"; then
            if "$check" "$name.partial" >/dev/null 2>&1; then
                mv "$name.partial" "$name"
                stat -c '%n %s bytes' "$name"
                sha256sum "$name"
                return
            fi
            mv "$name.partial" "$name.invalid.$attempt"
        fi
        if ((attempt < max_try)); then sleep "$delay"; fi
    done
    return 1
}

check_jar() { unzip -tq "$1"; }

failed=0
fetch beagle.27Jan18.7e1.jar https://faculty.washington.edu/browning/beagle/beagle.27Jan18.7e1.jar check_jar || failed=1
fetch beagle_5.5.pdf https://faculty.washington.edu/browning/beagle/beagle_5.5_17Dec24.pdf pdfinfo || failed=1
fetch chen_2021.pdf https://mdpi-res.com/d_attachment/animals/animals-11-00541/article_deploy/animals-11-00541-v3.pdf pdfinfo || failed=1
fetch yang_2026.pdf https://www.nature.com/articles/s41467-026-75219-x.pdf pdfinfo || failed=1
exit "$failed"
