#!/usr/bin/env bash
set -euo pipefail

# Automated smoke test for tev_parallel_adaptation (Python + ReportLab PDF + Pure-R plotting)
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_DIR="$(cd "${SCRIPT_DIR}/.." && pwd)"
PYTHON_BIN="${SV_GEA_PYTHON:-$(command -v python3)}"
PDF_PYTHON_BIN="${SV_GEA_PDF_PYTHON:-${PYTHON_BIN}}"
RSCRIPT_BIN="${1:-${SV_GEA_R_BIN:-$(command -v Rscript || true)}}"
TMP_OUT="$(mktemp -d /tmp/sv_gea_tev_smoke_XXXXXX)"
trap 'rm -rf "${TMP_OUT}"' EXIT

echo "=== 1. Python syntax check (${PYTHON_BIN}) ==="
"${PYTHON_BIN}" -m py_compile \
  "${SCRIPT_DIR}"/analysis/*.py \
  "${SCRIPT_DIR}"/plotting_py/*.py
echo "[OK] All Python scripts compiled cleanly."

echo "=== 2. Core Python CLI --help checks ==="
for pyf in \
  "${SCRIPT_DIR}/analysis/run_individual_partial_rda.py" \
  "${SCRIPT_DIR}/analysis/analyze_tev_parallel_regions.py" \
  "${SCRIPT_DIR}/analysis/extract_module1_plot_data.py" \
  "${SCRIPT_DIR}/plotting_py/plot_module1_suite.py" \
  "${SCRIPT_DIR}/plotting_py/build_parallel_charts.py" \
  "${SCRIPT_DIR}/plotting_py/build_tev29_charts_excel_md.py"; do
  "${PYTHON_BIN}" "${pyf}" --help >/dev/null
done
echo "[OK] Core analysis & plotting Python CLI --help interfaces verified."

echo "=== 3. End-to-end Python charts & TEV29 deliverables smoke test ==="
"${PYTHON_BIN}" "${SCRIPT_DIR}/plotting_py/build_parallel_charts.py" \
  --data-dir "${SCRIPT_DIR}/example_data" \
  --out-dir "${TMP_OUT}/py_charts"
test -s "${TMP_OUT}/py_charts/chart3_tev29_9region_af_heatmap.png"
test -s "${TMP_OUT}/py_charts/chart4_parallel_showcase_6loci.png"
echo "[OK] Python parallel enrichment charts verified."

"${PYTHON_BIN}" "${SCRIPT_DIR}/plotting_py/build_tev29_charts_excel_md.py" \
  --data-dir "${SCRIPT_DIR}/example_data" \
  --out-dir "${TMP_OUT}/py_tev29"
test -s "${TMP_OUT}/py_tev29/TEV29_气候适应转座子结构变异明细表_20261209.xlsx"
test -s "${TMP_OUT}/py_tev29/TEV29_气候适应转座子结构变异详细专业解析报告_20261209.md"
echo "[OK] Python TEV29 charts + Excel + Markdown generation verified."

echo "=== 4. End-to-end ReportLab PDF builder smoke test ==="
if "${PDF_PYTHON_BIN}" -c "import reportlab, PIL" 2>/dev/null; then
  for pdf_py in \
    "${SCRIPT_DIR}/plotting_py/build_tev29_pdf.py" \
    "${SCRIPT_DIR}/plotting_py/build_parallel_pdf.py" \
    "${SCRIPT_DIR}/plotting_py/build_module1_atlas_pdf.py" \
    "${SCRIPT_DIR}/plotting_py/build_module1_R_english_pdf.py"; do
    "${PDF_PYTHON_BIN}" "${pdf_py}" --help >/dev/null
  done
  "${PDF_PYTHON_BIN}" "${SCRIPT_DIR}/plotting_py/build_parallel_pdf.py" \
    --data-dir "${SCRIPT_DIR}/example_data" \
    --charts-dir "${TMP_OUT}/py_charts" \
    --out-pdf "${TMP_OUT}/test_parallel_report.pdf"
  test -s "${TMP_OUT}/test_parallel_report.pdf"
  echo "[OK] ReportLab PDF CLI & end-to-end compilation verified."
else
  echo "[SKIP] ReportLab PDF smoke test skipped (install reportlab or set SV_GEA_PDF_PYTHON)."
fi

echo "=== 5. End-to-end Pure-R English figure smoke test (SOX5 deep-dive) ==="
if [ -n "${RSCRIPT_BIN}" ] && "${RSCRIPT_BIN}" -e 'stopifnot(all(c("ggplot2","sf","scatterpie","ggrepel","patchwork","data.table","jpeg") %in% rownames(installed.packages())))' 2>/dev/null; then
  "${RSCRIPT_BIN}" "${SCRIPT_DIR}/plotting_R/run_all_module1.R" \
    --data-dir "${SCRIPT_DIR}/example_data" \
    --assets-dir "${REPO_DIR}/figures/shared/assets" \
    --out-dir "${TMP_OUT}/r_figs" \
    SOX5
  test -s "${TMP_OUT}/r_figs/FigM1_06_locus_SOX5_SV000026536_A1_R.png"
  test -s "${TMP_OUT}/r_figs/FigM1_06_locus_SOX5_SV000026536_A1_R.pdf"
  echo "[OK] Pure-R SOX5 7-panel English figure (PNG + vector PDF) verified."
else
  echo "[SKIP] Pure-R smoke test skipped (activate conda env from environment_r.yml or pass Rscript path)."
fi

echo "=== ALL SMOKE CHECKS PASSED ==="
