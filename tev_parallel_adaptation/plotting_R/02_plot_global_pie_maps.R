#!/usr/bin/env Rscript
# ==============================================================================
# 02_plot_global_pie_maps.R
# FigM1_02: Global Allele-Frequency Pie Maps & Geodesic Convergence Arcs (English)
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

build_single_world_pie_panel <- function(assets, g, m29, sp, panel_letter = "A", show_full_lbl = FALSE) {
  loc <- sp$locus
  af_col <- paste0(loc, "_af")
  n_col  <- paste0(loc, "_n")

  df <- data.frame(
    lon = g$lon,
    lat = g$lat,
    ALT = pmax(0, pmin(1, ifelse(is.na(g[[af_col]]), 0, g[[af_col]]))),
    n   = pmax(4, g[[n_col]])
  )
  df$REF <- 1 - df$ALT
  df$r   <- 1.20 + 0.25 * sqrt(df$n)
  df <- df[order(df$ALT), ]

  r_val <- m29$signed_r_best_env[m29$locus == loc][1]
  z_val <- m29$z[m29$locus == loc][1]

  p <- base_world_map(assets) +
    geom_scatterpie(
      data = df, aes(x = lon, y = lat, r = r),
      cols = c("ALT", "REF"), color = "#1E293B", linewidth = 0.25
    ) +
    scale_fill_manual(values = c("ALT" = sp$alt_col, "REF" = "#F8FAFC"), guide = "none") +
    labs(
      title = sprintf("(%s) %s | %s — %s (r=%+.2f, z=%.2f)", panel_letter, loc, sp$gene, sp$env, r_val, z_val),
      x = "Longitude (°E)", y = "Latitude (°N)"
    )

  for (ar in sp$arcs) {
    lbl <- if (show_full_lbl) ar$lbl else strsplit(ar$lbl, "\n")[[1]][1]
    ad <- make_parallel_arc_df(ar$p1[1], ar$p1[2], ar$p2[1], ar$p2[2], label = lbl, color = "#1E3A8A")
    p <- p +
      geom_path(data = ad$path, aes(x = lon, y = lat), color = "white", linewidth = 1.45, alpha = 0.85) +
      geom_path(data = ad$path, aes(x = lon, y = lat), color = "#1E3A8A", linewidth = 0.82, linetype = "dashed") +
      geom_label(data = ad$mid, aes(x = lon, y = lat, label = label),
                 size = 2.15, fontface = "bold", color = "#1E3A8A", fill = alpha("white", 0.92),
                 label.padding = unit(0.13, "lines"), label.size = 0.35, family = FIG_FONT)
  }
  p
}

plot_fig2_global_pie_maps_R <- function(assets, tabs) {
  g <- as.data.frame(tabs$groups)
  m29 <- as.data.frame(tabs$m29)

  panels <- lapply(seq_along(M1_SPECS), function(i) {
    build_single_world_pie_panel(assets, g, m29, M1_SPECS[[i]], LETTERS[i], show_full_lbl = FALSE)
  })

  # Panel H: Legend & Trans-Continental Summary Card (wide aspect matching world maps)
  leg_pies <- data.frame(
    x = c(2.4, 5.8, 9.2, 12.6, 16.0), y = rep(4.55, 5),
    ALT = c(0, 0.25, 0.50, 0.75, 1.0), REF = c(1, 0.75, 0.50, 0.25, 0),
    r = rep(0.46, 5), lab = c("AF = 0%", "25%", "50%", "75%", "100%")
  )
  p_h <- ggplot() +
    annotate("rect", xmin = 0.1, xmax = 24.4, ymin = 0.1, ymax = 6.0, fill = "#F8FAFC", color = "#CBD5E1", linewidth = 0.7) +
    annotate("text", x = 0.65, y = 5.55, label = "(H) Legend & Module 1 Trans-Continental Parallelism Summary",
             hjust = 0, fontface = "bold", size = 3.2, color = "#1B365D", family = FIG_FONT) +
    geom_scatterpie(data = leg_pies, aes(x = x, y = y, r = r), cols = c("ALT", "REF"), color = "#1E293B", linewidth = 0.3) +
    scale_fill_manual(values = c("ALT" = "#C81E1E", "REF" = "#F8FAFC"), guide = "none") +
    geom_text(data = leg_pies, aes(x = x, y = 3.88, label = lab), fontface = "bold", size = 2.45, family = FIG_FONT) +
    annotate("text", x = 0.65, y = 3.22, hjust = 0, size = 2.35, color = "#1E293B", family = FIG_FONT,
             label = "- Pie slice: Colored = ALT frequency; White = REF; Radius scales with sqrt(n) (84 groups / 1,505 birds)") +
    annotate("text", x = 0.65, y = 2.68, hjust = 0, size = 2.35, color = "#1E3A8A", family = FIG_FONT,
             label = "- Dashed blue arcs: Great-circle distance (km) & SV PC1-PC5 lineage distance between parallel regions") +
    annotate("text", x = 0.65, y = 2.00, hjust = 0, size = 2.30, color = "#334155", family = FIG_FONT,
             label = "1. SOX5 / ELOVL4 / HS3ST5 (bio18-): Europe + Tibet/NW Highland (6,996-7,627 km; PC = 0.37-0.53)") +
    annotate("text", x = 0.65, y = 1.50, hjust = 0, size = 2.30, color = "#334155", family = FIG_FONT,
             label = "2. chr1:164.9Mb (bio18-): N. America 65% + NW Highland 58% + Europe 50% (>10,000 km)") +
    annotate("text", x = 0.65, y = 1.00, hjust = 0, size = 2.30, color = "#334155", family = FIG_FONT,
             label = "3. PSMC3 / STARD13 (srad_wettest-): Europe/N. America + Yunnan-GZ/Tibet (6,620-12,233 km)") +
    annotate("text", x = 0.65, y = 0.50, hjust = 0, size = 2.30, color = "#334155", family = FIG_FONT,
             label = "4. PDE1C (wind_coldest+): N. America 47% + N. China 22% / Tibet 15% (11,998 km; PC = 0.58)") +
    coord_fixed(xlim = c(0, 24.5), ylim = c(0, 6.2), expand = FALSE) +
    theme_void()

  panels[[8]] <- p_h
  final_p <- wrap_plots(panels, ncol = 2) +
    plot_annotation(
      title = "Module 1: Global Allele-Frequency Pie Maps of 7 Trans-Continental Parallel Climate-Adaptation TEVs",
      theme = theme(plot.title = element_text(family = FIG_FONT, face = "bold", size = 12.8, hjust = 0.5))
    )
  save_plot_both(final_p, "FigM1_02_7loci_global_pie_maps_overview_R", width = 15.5, height = 10.6)
  invisible(final_p)
}

if (sys.nframe() == 0) {
  assets <- load_basemap_assets()
  tabs <- load_module1_tables()
  plot_fig2_global_pie_maps_R(assets, tabs)
}
