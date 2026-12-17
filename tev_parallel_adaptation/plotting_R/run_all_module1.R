#!/usr/bin/env Rscript
# ==============================================================================
# run_all_module1.R
# One-command master driver for all 12 Module 1 English publication figures (R)
#
# Usage:
#   Rscript plotting_R/run_all_module1.R                             # All 12 figures
#   Rscript plotting_R/run_all_module1.R maps                        # Fig 1–3 only
#   Rscript plotting_R/run_all_module1.R rda_pca                     # Fig 4–5 only
#   Rscript plotting_R/run_all_module1.R SOX5                        # Single locus deep-dive
#   Rscript plotting_R/run_all_module1.R --out-dir /tmp/m1_r SOX5    # Custom output dir
#
# Optional flags:
#   --data-dir DIR     Override input tables directory (default: ../example_data)
#   --assets-dir DIR   Override GIS basemap directory  (default: ../../figures/shared/assets)
#   --deliv-dir DIR    Override TEV29 summary tables   (default: same as --data-dir)
#   --out-dir DIR      Override output figure dir      (default: ../output_R)
# ==============================================================================

cmd_args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", cmd_args, value = TRUE)
WF_DIR <- if (length(file_arg) > 0) {
  normalizePath(dirname(sub("^--file=", "", file_arg[1])), mustWork = FALSE)
} else {
  normalizePath(getwd(), mustWork = FALSE)
}
Sys.setenv(M1_WF_DIR = WF_DIR)

raw_args <- commandArgs(trailingOnly = TRUE)
pos_args <- character(0)
i <- 1L
while (i <= length(raw_args)) {
  tok <- raw_args[i]
  if (tok %in% c("-h", "--help")) {
    cat(paste(
      "Usage: Rscript run_all_module1.R [--data-dir DIR] [--assets-dir DIR] [--deliv-dir DIR] [--out-dir DIR] [mode]",
      "  mode: all (default) | maps | rda_pca | SOX5 | ELOVL4 | HS3ST5 | chr1_164p9Mb | PSMC3 | PDE1C | STARD13",
      sep = "\n"
    ), "\n")
    quit(status = 0)
  } else if (tok == "--data-dir" && i < length(raw_args)) {
    Sys.setenv(M1_DATA_DIR = raw_args[i + 1L]); i <- i + 2L
  } else if (tok == "--assets-dir" && i < length(raw_args)) {
    Sys.setenv(M1_ASSETS_DIR = raw_args[i + 1L]); i <- i + 2L
  } else if (tok == "--deliv-dir" && i < length(raw_args)) {
    Sys.setenv(M1_DELIV_DIR = raw_args[i + 1L]); i <- i + 2L
  } else if (tok == "--out-dir" && i < length(raw_args)) {
    Sys.setenv(M1_OUT_DIR = raw_args[i + 1L]); i <- i + 2L
  } else {
    pos_args <- c(pos_args, tok); i <- i + 1L
  }
}

source(file.path(WF_DIR, "00_config_and_helpers.R"))
source(file.path(WF_DIR, "01_plot_climate_maps.R"))
source(file.path(WF_DIR, "02_plot_global_pie_maps.R"))
source(file.path(WF_DIR, "03_plot_china_detail_maps.R"))
source(file.path(WF_DIR, "04_plot_rda_manhattan_evidence.R"))
source(file.path(WF_DIR, "05_plot_pca_independence.R"))
source(file.path(WF_DIR, "06_plot_locus_deep_dive.R"))

mode <- if (length(pos_args) >= 1L) pos_args[1L] else "all"

message("Using DATA_DIR   = ", DATA_DIR)
message("Using ASSETS_DIR = ", ASSETS_DIR)
message("Using OUT_DIR    = ", OUT_DIR)
message("Loading basemap assets and Module 1 tables...")
assets <- load_basemap_assets()
tabs   <- load_module1_tables()

if (mode %in% c("all", "maps")) {
  plot_fig1_climate_maps_R(assets, tabs)
  plot_fig2_global_pie_maps_R(assets, tabs)
  plot_fig3_china_detail_maps_R(assets, tabs)
}
if (mode %in% c("all", "rda_pca")) {
  plot_fig4_rda_manhattan_R(tabs)
  plot_fig5_pca_independence_R(tabs)
}
if (mode == "all") {
  for (idx in seq_along(M1_SPECS)) {
    plot_single_locus_deep_dive_R(assets, tabs, idx + 5, M1_SPECS[[idx]])
  }
} else if (!(mode %in% c("maps", "rda_pca"))) {
  hit <- which(sapply(M1_SPECS, function(s) tolower(s$short) == tolower(mode) || tolower(s$locus) == tolower(mode)))
  if (length(hit) == 0) {
    stop("Unknown argument: ", mode, ". Use 'all', 'maps', 'rda_pca', or a gene name (SOX5, ELOVL4, HS3ST5, chr1_164p9Mb, PSMC3, PDE1C, STARD13).")
  }
  for (idx in hit) plot_single_locus_deep_dive_R(assets, tabs, idx + 5, M1_SPECS[[idx]])
}

message("Done! All requested R figures saved in: ", OUT_DIR)
