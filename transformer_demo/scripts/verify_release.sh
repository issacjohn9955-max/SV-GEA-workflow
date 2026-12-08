#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")/.."
source scripts/runtime.sh
"$PY" -m unittest discover -s tests
for i in {1..7}; do
    for ext in png pdf svg; do test -s "figures/fig_t$i/fig_t$i.$ext"; done
done
pdfinfo ChickenSV_Transformer_Demo_Report_CN.pdf | awk '/^Pages:/{if ($2<15) exit 1; print}'
if [[ -s SHA256SUMS ]]; then sha256sum -c SHA256SUMS --quiet; fi
