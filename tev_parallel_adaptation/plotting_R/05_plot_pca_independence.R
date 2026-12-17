#!/usr/bin/env Rscript
# ==============================================================================
# 05_plot_pca_independence.R
# FigM1_05: Genome-Wide SV PCA (PC1 vs PC2) Carrier Overlay (English)
# ==============================================================================

.m1_script_dir <- function() {
  wf <- Sys.getenv("M1_WF_DIR", unset = "")
  if (nzchar(wf)) return(wf)
  ca <- commandArgs(trailingOnly = FALSE)
  fa <- grep("^--file=", ca, value = TRUE)
  if (length(fa) > 0) return(normalizePath(dirname(sub("^--file=", "", fa[1])), mustWork = FALSE))
  normalizePath(getwd(), mustWork = FALSE)
}
if (!exists("load_basemap_assets", mode = "function")) {
  source(file.path(.m1_script_dir(), "00_config_and_helpers.R"))
}

plot_fig5_pca_independence_R <- function(tabs) {
  ind <- as.data.frame(tabs$ind)
  ind_maj <- ind[ind$region %in% MAJOR_9, ]
  ind_maj$reg_en <- factor(unname(REG_EN_SHORT[ind_maj$region]), levels = names(REG_COLORS_EN))

  p0 <- ggplot(ind_maj, aes(x = PC1, y = PC2, color = reg_en)) +
    geom_point(size = 1.1, alpha = 0.72) +
    scale_color_manual(values = REG_COLORS_EN, name = NULL) +
    labs(title = "(A) Population Structure (N=1,505; 9 Regions)", x = "SV PC1", y = "SV PC2") +
    theme_m1(base_size = 8.4) +
    theme(legend.position = c(0.28, 0.23), legend.text = element_text(size = 6.5),
          legend.key.size = unit(0.24, "cm")) +
    guides(color = guide_legend(ncol = 2, override.aes = list(size = 2.0, alpha = 0.95)))

  panels <- list(p0)
  for (i in seq_along(M1_SPECS)) {
    sp <- M1_SPECS[[i]]
    loc <- sp$locus
    g0 <- ind[!is.na(ind[[loc]]) & ind[[loc]] == 0, ]
    g1 <- ind[!is.na(ind[[loc]]) & ind[[loc]] == 1, ]
    g2 <- ind[!is.na(ind[[loc]]) & ind[[loc]] == 2, ]

    pi <- ggplot() +
      geom_point(data = g0, aes(x = PC1, y = PC2), color = "#E2E8F0", size = 0.85, alpha = 0.55) +
      geom_point(data = g1, aes(x = PC1, y = PC2), shape = 21, fill = "#F59E0B", color = "#78350F", size = 1.55, stroke = 0.25, alpha = 0.86) +
      geom_point(data = g2, aes(x = PC1, y = PC2), shape = 21, fill = sp$alt_col, color = "black", size = 2.15, stroke = 0.35, alpha = 0.95) +
      labs(
        title = sprintf("(%s) %s (%s)\nHet=%d | Hom=%d", LETTERS[i + 1], sp$short, sp$env, nrow(g1), nrow(g2)),
        x = if (i >= 4) "SV PC1" else NULL,
        y = if (i == 4) "SV PC2" else NULL
      ) +
      theme_m1(base_size = 8.4)
    panels[[i + 1]] <- pi
  }

  final_p <- wrap_plots(panels, ncol = 4) +
    plot_annotation(
      title = "Genetic Lineage Independence: Module 1 TEV Carriers Across Genome-Wide SV PCA (PC1 vs PC2)",
      subtitle = "Grey = 0/0 (Ref); Amber = 0/1 (Het); Dark Colored = 1/1 (Alt Hom). European/North American and Tibetan/NW carriers occupy distinct PCA clusters.",
      theme = theme(
        plot.title = element_text(family = FIG_FONT, face = "bold", size = 12.2, hjust = 0.5),
        plot.subtitle = element_text(family = FIG_FONT, size = 8.5, hjust = 0.5, color = "#475569")
      )
    )
  save_plot_both(final_p, "FigM1_05_PCA_genetic_independence_7loci_R", width = 15.5, height = 7.8)
  invisible(final_p)
}

if (sys.nframe() == 0) {
  tabs <- load_module1_tables()
  plot_fig5_pca_independence_R(tabs)
}
