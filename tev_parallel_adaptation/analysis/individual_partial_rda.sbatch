#!/bin/bash
#SBATCH --job-name=sv_ind_partial_rda
#SBATCH --cpus-per-task=32
#SBATCH --mem=64G
#SBATCH --time=02:00:00
#SBATCH --output=individual_partial_rda_%j.out
#SBATCH --error=individual_partial_rda_%j.err
# Optional: specify your cluster partition / nodelist via sbatch CLI:
#   sbatch -p <partition> --nodelist=<node> individual_partial_rda.sbatch

set -euo pipefail

# Override these paths via environment variables before sbatch submission
REPO_DIR="${SV_GEA_REPO:-$(pwd)}"
DATA_DIR="${SV_GEA_DATA:?Set SV_GEA_DATA to final_panel_imputed_v1 directory}"
PROD_DIR="${SV_GEA_PROD:?Set SV_GEA_PROD to production PC5/K10 run directory}"
ANALYSIS_DIR="${SV_GEA_ANALYSIS:-${PROD_DIR}/analysis}"
OUT_DIR="${SV_GEA_OUT_DIR:-${ANALYSIS_DIR}/individual_partial_rda_pc5_vif5}"
PYTHON_BIN="${SV_GEA_PYTHON:-python3}"
RSCRIPT_BIN="${SV_GEA_RSCRIPT:-Rscript}"

export OPENBLAS_NUM_THREADS="${SLURM_CPUS_PER_TASK:-16}"
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-16}"
export MKL_NUM_THREADS="${SLURM_CPUS_PER_TASK:-16}"

"${PYTHON_BIN}" "${REPO_DIR}/tev_parallel_adaptation/analysis/run_individual_partial_rda.py" \
  --repo-dir "${REPO_DIR}" \
  --data-dir "${DATA_DIR}" \
  --prod-dir "${PROD_DIR}" \
  --analysis-dir "${ANALYSIS_DIR}" \
  --out-dir "${OUT_DIR}" \
  --rscript "${RSCRIPT_BIN}"
