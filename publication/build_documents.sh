#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
python3 scripts/slides.py
(cd manuscript && pandoc manuscript_en.md -o manuscript_en.docx)
(cd slides && pandoc phase_report_zh.md --slide-level=2 -o phase_report_zh.pptx)
