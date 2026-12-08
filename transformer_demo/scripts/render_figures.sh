#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")/.."
source scripts/runtime.sh
copy_inputs() {
    local id=$1
    shift
    mkdir -p "figures/$id/data"
    for file in "$@"; do cp -- "$file" "figures/$id/data/"; done
}
copy_inputs fig_t1 results/{data_audit.json,data_histograms.tsv,data_chromosomes.tsv,architecture.json}
copy_inputs fig_t2 logs/main_{T1,B2,T_no_bp}.tsv
copy_inputs fig_t3 results/main_{metrics,bootstrap,coverage_test,reliability,thresholds,strata,confusion}.tsv
copy_inputs fig_t4 results/representation_{binned,diagnostics}.tsv
copy_inputs fig_t5 results/attention_{windows.tsv,correlations.tsv,matrices.npz}
copy_inputs fig_t6 results/environment_{oof_metrics,oof_binned,fold_metrics}.tsv
copy_inputs fig_t7 results/main_{metrics,bootstrap,strata,confusion}.tsv
for i in {1..7}; do "$PY" "figures/fig_t$i/plot.py"; done
