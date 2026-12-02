#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
python3 scripts/slides.py
(cd manuscript && pandoc manuscript_en.md -o manuscript_en.docx)
