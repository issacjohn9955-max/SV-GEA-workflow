#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")/.."
done_stages=0
for entry in 'Data|reports/01_data_processing.md' 'Architecture|reports/02_model_architecture.md' \
             'Training|reports/03_self_supervised_training.md' 'Benchmark|reports/04_imputation_benchmark.md' \
             'Representations|reports/05_genomic_representation.md' 'Spatial OOF|reports/06_environment_prediction.md' \
             'Figures|figures/fig_t7/fig_t7.png' 'PDF|ChickenSV_Transformer_Demo_Report_CN.pdf'; do
    IFS='|' read -r stage output <<< "$entry"
    if [[ -s $output ]]; then
        printf '%-18s complete\n' "$stage"
        done_stages=$((done_stages+1))
    else
        printf '%-18s pending or in progress\n' "$stage"
    fi
done
printf 'Artifacts present: %d/8 (%d%%)\n' "$done_stages" "$((done_stages*100/8))"
for log in logs/{demo,training,evaluation_main,evaluation_spatial,stici_probe}.log; do
    if [[ -r $log ]]; then
        printf '\n%s\n' "$log"
        tail -n 2 "$log"
    fi
done
