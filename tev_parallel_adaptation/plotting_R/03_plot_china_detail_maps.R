#!/usr/bin/env Rscript
# ==============================================================================
# 03_plot_china_detail_maps.R
# FigM1_03: China & Plateau Detail Pie Maps + 6-Region AF Comparison (English)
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

build_single_china_pie_panel <- function(assets, g, sp, panel_letter = "A") {
  loc <- sp$locus
  af_col <- paste0(loc, "_af")
  n_col  <- paste0(loc, "_n")
  g_cn <- g[g$lon >= 72 & g$lon <= 136 & g$lat >= 15 & g$lat <= 54, ]

  df <- data.frame(
    group = g_cn$group, lon = g_cn$lon, lat = g_cn$lat,
    ALT = pmax(0, pmin(1, ifelse(is.na(g_cn[[af_col]]), 0, g_cn[[af_col]]))),
    n   = pmax(4, g_cn[[n_col]])
  )
  df$REF <- 1 - df$ALT
  df$r   <- 0.64 + 0.14 * sqrt(df$n)
  df <- df[order(df$ALT), ]

  pk <- df[df$group %in% sp$cn_peaks, ]
  pk$lbl <- sprintf("%s: %.0f%%", pk$group, pk$ALT * 100)

  base_china_map(assets) +
    geom_scatterpie(
      data = df, aes(x = lon, y = lat, r = r),
      cols = c("ALT", "REF"), color = "#1E293B", linewidth = 0.25
    ) +
    scale_fill_manual(values = c("ALT" = sp$alt_col, "REF" = "#F8FAFC"), guide = "none") +
    ggrepel::geom_label_repel(
      data = pk, aes(x = lon, y = lat, label = lbl),
      size = 2.3, fontface = "bold", color = "#111827",
      fill = alpha("white", 0.90), segment.color = sp$alt_col, segment.size = 0.4,
      label.padding = unit(0.11, "lines"), label.size = 0.35, box.padding = 0.45,
      family = FIG_FONT, seed = 42
    ) +
    labs(title = sprintf("(%s) %s | %s (%s)", panel_letter, loc, sp$gene, sp$env),
         x = "Longitude (°E)", y = "Latitude (°N)")
}

plot_fig3_china_detail_maps_R <- function(assets, tabs) {
  g <- as.data.frame(tabs$groups)
  panels <- lapply(seq_along(M1_SPECS), function(i) {
    build_single_china_pie_panel(assets, g, M1_SPECS[[i]], LETTERS[i])
  })

  # Panel H: 6-Region China AF Heatmap
  cn_regs <- c("西北干旱/黄土高原(NW)", "青藏高原(>2800m)", "华北/东北温带(NC)",
               "云贵/横断高原(YG)", "华中/华东/西南盆地(EC)", "华南/岭南湿热区(SC)")
  hm_rows <- list()
  for (sp in M1_SPECS) {
    loc <- sp$locus
    af_c <- paste0(loc, "_af"); n_c <- paste0(loc, "_n")
    vals <- sapply(cn_regs, function(rg) {
      sg <- g[g$region == rg, ]
      tn <- sum(sg[[n_c]], na.rm = TRUE)
      ta <- sum(ifelse(is.na(sg[[af_c]]), 0, sg[[af_c]]) * 2 * sg[[n_c]], na.rm = TRUE)
      if (tn > 0) ta / (2 * tn) * 100 else 0
    })
    hm_rows[[loc]] <- data.frame(
      locus_lbl = paste0(sp$short, "\n(", sp$env, ")"),
      region = factor(unname(REG_EN_SHORT[cn_regs]), levels = unname(REG_EN_SHORT[cn_regs])),
      af_pct = vals,
      rel_af = vals / max(max(vals), 1.0)
    )
  }
  hm_df <- bind_rows(hm_rows)
  hm_df$locus_lbl <- factor(hm_df$locus_lbl, levels = rev(unique(hm_df$locus_lbl)))

  p_h <- ggplot(hm_df, aes(x = region, y = locus_lbl, fill = rel_af)) +
    geom_tile(color = "white", linewidth = 0.4) +
    geom_text(aes(label = sprintf("%.1f%%", af_pct), color = rel_af > 0.62), fontface = "bold", size = 2.6, family = FIG_FONT) +
    scale_fill_distiller(palette = "YlOrRd", direction = 1, limits = c(0, 1), guide = "none") +
    scale_color_manual(values = c("FALSE" = "#111827", "TRUE" = "white"), guide = "none") +
    labs(title = "(H) Regional AF Across 6 Chinese Eco-Zones (Row-Normalized Fill)", x = NULL, y = NULL) +
    theme_m1(base_size = 8.2) +
    theme(axis.text.x = element_text(angle = 20, hjust = 1), panel.grid = element_blank())

  panels[[8]] <- p_h
  final_p <- wrap_plots(panels, ncol = 2) +
    plot_annotation(
      title = "Module 1: China & Plateau Provincial Allele-Frequency Pie Maps with Peak Populations",
      theme = theme(plot.title = element_text(family = FIG_FONT, face = "bold", size = 12.6, hjust = 0.5))
    )
  save_plot_both(final_p, "FigM1_03_7loci_china_plateau_detail_maps_R", width = 14.5, height = 15.2)
  invisible(final_p)
}

if (sys.nframe() == 0) {
  assets <- load_basemap_assets()
  tabs <- load_module1_tables()
  plot_fig3_china_detail_maps_R(assets, tabs)
}
