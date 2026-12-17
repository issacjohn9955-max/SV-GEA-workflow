#!/usr/bin/env Rscript
# ==============================================================================
# 01_plot_climate_maps.R
# FigM1_01: Global & China Detail Maps of Module 1 Climate Drivers (English)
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

plot_fig1_climate_maps_R <- function(assets, tabs) {
  g <- as.data.frame(tabs$groups)
  g_cn <- g[g$lon >= 72 & g$lon <= 136 & g$lat >= 15 & g$lat <= 54, ]

  drivers <- list(
    list(col="bio18", title="A. Warmest-Quarter Precipitation (bio18, mm) — Low-Summer-Rain Convergence",
         pal="YlGnBu", dir=1,
         arcs=list(list(p1=c(10.3,43.5), p2=c(86.9,29.1), lbl="Low-Summer-Rain Bridge (7,259 km)", col="#B91C1C"))),
    list(col="srad_wettest", title="B. Wettest-Quarter Solar Radiation (srad_wettest, W/m²) — Low-Radiation Convergence",
         pal="Spectral", dir=-1,
         arcs=list(list(p1=c(-74.0,40.5), p2=c(10.3,43.5), lbl="Trans-Atlantic Low Rad. (6,620 km)", col="#6D28D9"),
                   list(p1=c(10.3,43.5), p2=c(101.0,28.5), lbl="Eurasian Low-Rad. Bridge", col="#6D28D9"))),
    list(col="wind_coldest", title="C. Coldest-Quarter Wind Speed (wind_coldest, m/s) — High-Cold-Wind Convergence",
         pal="PuBuGn", dir=1,
         arcs=list(list(p1=c(-74.0,40.5), p2=c(86.9,29.1), lbl="Trans-Pacific High Cold Wind (11,998 km)", col="#0F766E")))
  )

  row_plots <- list()
  for (i in seq_along(drivers)) {
    dr <- drivers[[i]]
    lims <- quantile(g[[dr$col]], probs = c(0.02, 0.98), na.rm = TRUE)

    pw <- base_world_map(assets) +
      geom_point(data = g, aes(x = lon, y = lat, fill = .data[[dr$col]], size = n_samples),
                 shape = 21, color = "#1E293B", stroke = 0.45, alpha = 0.92) +
      scale_fill_distiller(palette = dr$pal, direction = dr$dir, limits = lims, oob = squish, name = dr$col) +
      scale_size_continuous(range = c(2.0, 6.2), guide = "none") +
      labs(title = dr$title, x = if (i == 3) "Longitude (°E)" else NULL, y = "Latitude (°N)")

    for (ar in dr$arcs) {
      ad <- make_parallel_arc_df(ar$p1[1], ar$p1[2], ar$p2[1], ar$p2[2], label = ar$lbl, color = ar$col)
      pw <- pw +
        geom_path(data = ad$path, aes(x = lon, y = lat), color = "white", linewidth = 1.5, alpha = 0.85) +
        geom_path(data = ad$path, aes(x = lon, y = lat), color = ar$col, linewidth = 0.85, linetype = "dashed") +
        geom_label(data = ad$mid, aes(x = lon, y = lat, label = label),
                   size = 2.35, fontface = "bold", color = ar$col, fill = alpha("white", 0.92),
                   label.padding = unit(0.14, "lines"), label.size = 0.35, family = FIG_FONT)
    }

    pc <- base_china_map(assets) +
      geom_point(data = g_cn, aes(x = lon, y = lat, fill = .data[[dr$col]], size = n_samples),
                 shape = 21, color = "#1E293B", stroke = 0.45, alpha = 0.92) +
      scale_fill_distiller(palette = dr$pal, direction = dr$dir, limits = lims, oob = squish, name = dr$col) +
      scale_size_continuous(range = c(2.2, 6.5), guide = "none") +
      labs(title = sprintf("China & Plateau Detail (%s)", dr$col), x = if (i == 3) "Longitude (°E)" else NULL, y = NULL)

    row_plots[[i]] <- (pw + theme(legend.position = "none")) + pc + plot_layout(widths = c(1.55, 1.0))
  }

  final_p <- wrap_plots(row_plots, ncol = 1) +
    plot_annotation(
      title = "Module 1 Dominant Climate Drivers Across 84 Environmental Groups (Point Size Proportional to n)",
      theme = theme(plot.title = element_text(family = FIG_FONT, face = "bold", size = 12.5, hjust = 0.5))
    )
  save_plot_both(final_p, "FigM1_01_climate_drivers_world_china_maps_R", width = 14.5, height = 11.2)
  invisible(final_p)
}

if (sys.nframe() == 0) {
  assets <- load_basemap_assets()
  tabs <- load_module1_tables()
  plot_fig1_climate_maps_R(assets, tabs)
}
