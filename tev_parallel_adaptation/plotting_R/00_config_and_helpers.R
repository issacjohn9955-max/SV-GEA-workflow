# ==============================================================================
# 00_config_and_helpers.R
# Module 1 (7 Trans-Continental Parallel Climate-Adaptation TEVs)
# Equivalent R Plotting Infrastructure (100% English Publication Figures)
# Stack: ggplot2 + sf + scatterpie + ggrepel + patchwork + jpeg + scales
# ==============================================================================

# Auto-detect conda PROJ/GDAL data dirs BEFORE loading `sf` (works even without `conda activate`)
.conda_root <- dirname(dirname(R.home()))
.proj_dir   <- file.path(.conda_root, "share", "proj")
.gdal_dir   <- file.path(.conda_root, "share", "gdal")
if (dir.exists(.proj_dir) && !nzchar(Sys.getenv("PROJ_DATA", unset = ""))) {
  Sys.setenv(PROJ_LIB = .proj_dir, PROJ_DATA = .proj_dir)
}
if (dir.exists(.gdal_dir) && !nzchar(Sys.getenv("GDAL_DATA", unset = ""))) {
  Sys.setenv(GDAL_DATA = .gdal_dir)
}

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(data.table)
  library(sf)
  library(scatterpie)
  library(ggrepel)
  library(patchwork)
  library(viridis)
  library(jpeg)
  library(grid)
  library(scales)
})

# ------------------------------------------------------------------------------
# 1. Directory Configuration (auto-resolved relative to repo; overridable via env)
# ------------------------------------------------------------------------------
.resolve_script_dir <- function() {
  wf_env <- Sys.getenv("M1_WF_DIR", unset = "")
  if (nzchar(wf_env)) return(normalizePath(wf_env, mustWork = FALSE))
  cmd_args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", cmd_args, value = TRUE)
  if (length(file_arg) > 0) {
    return(normalizePath(dirname(sub("^--file=", "", file_arg[1])), mustWork = FALSE))
  }
  normalizePath(getwd(), mustWork = FALSE)
}

WF_DIR     <- .resolve_script_dir()
MODULE_DIR <- normalizePath(file.path(WF_DIR, ".."), mustWork = FALSE)
REPO_DIR   <- normalizePath(file.path(MODULE_DIR, ".."), mustWork = FALSE)

BASE_DIR   <- Sys.getenv("M1_BASE_DIR",   unset = MODULE_DIR)
DATA_DIR   <- Sys.getenv("M1_DATA_DIR",   unset = file.path(BASE_DIR, "example_data"))
ASSETS_DIR <- Sys.getenv("M1_ASSETS_DIR", unset = file.path(REPO_DIR, "figures", "shared", "assets"))
DELIV_DIR  <- Sys.getenv("M1_DELIV_DIR",  unset = DATA_DIR)
OUT_DIR    <- Sys.getenv("M1_OUT_DIR",    unset = file.path(BASE_DIR, "output_R"))
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------------------------
# 2. Clean Publication Sans-Serif Theme (100% English Journal Typography)
# ------------------------------------------------------------------------------
FIG_FONT <- "sans"

theme_m1 <- function(base_size = 9) {
  theme_minimal(base_size = base_size, base_family = FIG_FONT) +
    theme(
      plot.title = element_text(face = "bold", size = base_size + 0.8, hjust = 0, color = "#0F172A"),
      plot.subtitle = element_text(size = base_size - 0.6, color = "#475569"),
      axis.title = element_text(size = base_size - 0.2, color = "#1E293B"),
      axis.text = element_text(size = base_size - 1.0, color = "#334155"),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(color = "#CBD5E1", linetype = "dotted", linewidth = 0.3),
      legend.background = element_rect(fill = alpha("white", 0.90), color = "#CBD5E1", linewidth = 0.3),
      legend.key.size = unit(0.34, "cm")
    )
}

# ------------------------------------------------------------------------------
# 3. Basemap Assets (Exact SV-GEA-workflow Natural Earth + China GIS Vectors)
# ------------------------------------------------------------------------------
sf::sf_use_s2(FALSE)
if (dir.exists(.proj_dir)) suppressWarnings(try(sf::sf_proj_search_paths(.proj_dir), silent = TRUE))

load_basemap_assets <- function() {
  ne_raw <- jpeg::readJPEG(file.path(ASSETS_DIR, "NE1_50M_SR_W.jpg"))
  ne_soft <- ne_raw * 0.42 + 0.58
  crop_ne <- function(lon0, lon1, lat0, lat1) {
    H <- dim(ne_soft)[1]; W <- dim(ne_soft)[2]
    x0 <- max(1, round((lon0 + 180) / 360 * W))
    x1 <- min(W, round((lon1 + 180) / 360 * W))
    y0 <- max(1, round((90 - lat1) / 180 * H))
    y1 <- min(H, round((90 - lat0) / 180 * H))
    ne_soft[y0:y1, x0:x1, , drop = FALSE]
  }
  read_clean_sf <- function(fname) {
    suppressWarnings(sf::st_set_crs(sf::st_read(file.path(ASSETS_DIR, fname), quiet = TRUE), NA))
  }
  list(
    world_sf    = read_clean_sf("world_countries_110m.geojson"),
    china_sf    = read_clean_sf("china_provinces.geojson"),
    maritime_sf = read_clean_sf("china_maritime.geojson"),
    ne_world    = grid::rasterGrob(crop_ne(-112, 146, 3, 60), width = unit(1, "npc"), height = unit(1, "npc"), interpolate = TRUE),
    ne_china    = grid::rasterGrob(crop_ne(72, 136, 15, 54),  width = unit(1, "npc"), height = unit(1, "npc"), interpolate = TRUE)
  )
}

base_world_map <- function(assets, xlim = c(-110, 146), ylim = c(3, 60)) {
  ggplot() +
    annotation_custom(assets$ne_world, xmin = -112, xmax = 146, ymin = 3, ymax = 60) +
    geom_sf(data = assets$world_sf, fill = NA, color = "#64748B", linewidth = 0.25) +
    geom_sf(data = assets$maritime_sf, color = "#475569", linewidth = 0.40, linetype = "dashed") +
    coord_sf(xlim = xlim, ylim = ylim, expand = FALSE, datum = NA) +
    scale_x_continuous(breaks = seq(-100, 140, by = 50)) +
    scale_y_continuous(breaks = seq(10, 60, by = 10)) +
    theme_m1(base_size = 8.5) +
    theme(
      panel.background = element_rect(fill = "#DCECF5", color = "#475569", linewidth = 0.5),
      panel.border = element_rect(fill = NA, color = "#475569", linewidth = 0.5),
      axis.title = element_text(size = 8)
    )
}

base_china_map <- function(assets, xlim = c(72, 136), ylim = c(15, 54)) {
  ggplot() +
    annotation_custom(assets$ne_china, xmin = 72, xmax = 136, ymin = 15, ymax = 54) +
    geom_sf(data = assets$world_sf, fill = NA, color = "#94A3B8", linewidth = 0.20) +
    geom_sf(data = assets$china_sf, fill = NA, color = "#475569", linewidth = 0.35) +
    geom_sf(data = assets$maritime_sf, color = "#1E3A5F", linewidth = 0.65, linetype = "dashed") +
    coord_sf(xlim = xlim, ylim = ylim, expand = FALSE, datum = NA) +
    scale_x_continuous(breaks = seq(80, 130, by = 10)) +
    scale_y_continuous(breaks = seq(15, 50, by = 5)) +
    theme_m1(base_size = 8.5) +
    theme(
      panel.background = element_rect(fill = "#DCECF5", color = "#475569", linewidth = 0.5),
      panel.border = element_rect(fill = NA, color = "#475569", linewidth = 0.5),
      axis.title = element_text(size = 8)
    )
}

# ------------------------------------------------------------------------------
# 4. Bounded Geodesic / Smooth Trans-Continental Arc Builder
# ------------------------------------------------------------------------------
make_parallel_arc_df <- function(lon1, lat1, lon2, lat2, n = 80, label = "", color = "#1E3A8A") {
  p1 <- lat1 * pi / 180; l1 <- lon1 * pi / 180
  p2 <- lat2 * pi / 180; l2 <- lon2 * pi / 180
  v1 <- c(cos(p1)*cos(l1), cos(p1)*sin(l1), sin(p1))
  v2 <- c(cos(p2)*cos(l2), cos(p2)*sin(l2), sin(p2))
  dot <- max(-1, min(1, sum(v1 * v2)))
  omega <- acos(dot)
  ts <- seq(0, 1, length.out = n)
  if (omega < 1e-6) {
    lons <- c(lon1, lon2); lats <- c(lat1, lat2)
  } else {
    pts <- sapply(ts, function(t) (sin((1 - t)*omega)*v1 + sin(t*omega)*v2) / sin(omega))
    lats <- asin(pmax(-1, pmin(1, pts[3, ]))) * 180 / pi
    lons <- atan2(pts[2, ], pts[1, ]) * 180 / pi
    if (max(abs(diff(lons))) > 150 || max(lats) > 55.5) {
      xm <- 0.5 * (lon1 + lon2)
      peak_lat <- min(53.5, max(lat1, lat2) + 11.5)
      ym <- 2.0 * peak_lat - 0.5 * (lat1 + lat2)
      lons <- (1 - ts)^2 * lon1 + 2 * (1 - ts) * ts * xm + ts^2 * lon2
      lats <- (1 - ts)^2 * lat1 + 2 * (1 - ts) * ts * ym + ts^2 * lat2
    }
  }
  mid <- floor(length(lons) / 2)
  list(
    path = data.frame(lon = lons, lat = lats, color = color),
    mid  = data.frame(lon = lons[mid], lat = min(lats[mid] + 1.3, 52.0), label = label, color = color)
  )
}

# ------------------------------------------------------------------------------
# 5. Region Mapping (Raw TSV Keys -> Clean English Labels) & Module 1 Specs
# ------------------------------------------------------------------------------
MAJOR_9 <- c(
  "北美温带(NA)", "欧洲温带/地中海(EU)", "西北干旱/黄土高原(NW)",
  "青藏高原(>2800m)", "华北/东北温带(NC)", "云贵/横断高原(YG)",
  "华中/华东/西南盆地(EC)", "华南/岭南湿热区(SC)", "东南亚/滇南热带(SEA)"
)

REG_EN <- c(
  "北美温带(NA)"           = "North America (NA)",
  "欧洲温带/地中海(EU)"    = "Europe (EU)",
  "西北干旱/黄土高原(NW)"  = "NW Highland",
  "青藏高原(>2800m)"       = "Tibetan Plateau",
  "华北/东北温带(NC)"      = "North China",
  "云贵/横断高原(YG)"      = "Yunnan-Guizhou",
  "华中/华东/西南盆地(EC)" = "East/Central China",
  "华南/岭南湿热区(SC)"    = "South China",
  "东南亚/滇南热带(SEA)"   = "SE Asia",
  "南亚热带(SA)"           = "South Asia",
  "东北亚/日韩(NEA)"       = "NE Asia"
)

REG_EN_SHORT <- c(
  "北美温带(NA)"           = "N. America",
  "欧洲温带/地中海(EU)"    = "Europe",
  "西北干旱/黄土高原(NW)"  = "NW Highland",
  "青藏高原(>2800m)"       = "Tibet",
  "华北/东北温带(NC)"      = "N. China",
  "云贵/横断高原(YG)"      = "Yunnan-GZ",
  "华中/华东/西南盆地(EC)" = "E/C China",
  "华南/岭南湿热区(SC)"    = "S. China",
  "东南亚/滇南热带(SEA)"   = "SE Asia",
  "南亚热带(SA)"           = "S. Asia",
  "东北亚/日韩(NEA)"       = "NE Asia"
)

REG_COLORS_EN <- c(
  "N. America"  = "#1D4ED8",
  "Europe"      = "#EA580C",
  "NW Highland" = "#92400E",
  "Tibet"       = "#7C3AED",
  "N. China"    = "#475569",
  "Yunnan-GZ"   = "#0891B2",
  "E/C China"   = "#65A30D",
  "S. China"    = "#DC2626",
  "SE Asia"     = "#15803D"
)

M1_SPECS <- list(
  list(locus="SV000026536_A1", gene="SOX5", short="SOX5",
       te="LTR/ERV2 (RSV_INT) 7,531 bp INS",
       env="bio18", env_en="Warmest-Quarter Precip. bio18 (mm)", sign=-1, chrom="1", pos=65991669, alt_col="#C81E1E",
       arcs=list(list(p1=c(10.3,43.5), p2=c(86.9,29.1), lbl="7,259 km | PC=0.53\nEU 59.5% vs Tibet 13.4% (Peak 60%)")),
       cn_peaks=c("E013","E017","E009","E082")),
  list(locus="SV000019070_A1", gene="ELOVL4", short="ELOVL4",
       te="LTR/ERV3 (GGERVL-A) 3,047 bp INS",
       env="bio18", env_en="Warmest-Quarter Precip. bio18 (mm)", sign=-1, chrom="3", pos=78952945, alt_col="#B91C1C",
       arcs=list(list(p1=c(5.5,48.0), p2=c(102.0,30.1), lbl="7,627 km | PC=0.37\nEU 13.8% vs Tibet 11.1% / NC 7.5%")),
       cn_peaks=c("E054","E039","E013")),
  list(locus="SV000018242_A1", gene="HS3ST5 (22.6 kb up)", short="HS3ST5",
       te="DNA/TcMar (Mariner1b) 122 bp DEL",
       env="bio18", env_en="Warmest-Quarter Precip. bio18 (mm)", sign=-1, chrom="3", pos=64349049, alt_col="#D97706",
       arcs=list(list(p1=c(10.3,43.5), p2=c(79.9,37.1), lbl="6,996 km | PC=0.48\nEU 30.2% vs NW 21.7% / Tibet 14.2%")),
       cn_peaks=c("E017","E016","E009")),
  list(locus="SV000033590_A1", gene="chr1:164.9Mb (Intergenic)", short="chr1_164p9Mb",
       te="LTR/ERV3 (GGLTR3E1) 100 bp INS",
       env="bio18", env_en="Warmest-Quarter Precip. bio18 (mm)", sign=-1, chrom="1", pos=164860658, alt_col="#EA580C",
       arcs=list(list(p1=c(-76.0,39.5), p2=c(8.0,47.0), lbl="6,400+ km (NA 65% vs EU 50%)"),
                 list(p1=c(8.0,47.0), p2=c(88.0,38.0), lbl="6,600 km (EU 50% vs NW 58%)")),
       cn_peaks=c("E012","E009","E016")),
  list(locus="SV000050372_A1", gene="PSMC3", short="PSMC3",
       te="LINE/CR1 (CR1_GG) 53 bp DEL",
       env="srad_wettest", env_en="Wettest-Quarter Solar Rad. srad_wettest (W/m^2)", sign=-1, chrom="5", pos=22406751, alt_col="#7C3AED",
       arcs=list(list(p1=c(-74.0,40.5), p2=c(10.3,43.5), lbl="6,620 km | PC=0.74\nNA 51.9% vs EU 56.0%"),
                 list(p1=c(10.3,43.5), p2=c(102.1,28.2), lbl="8,200 km\nEU 56% vs YG 29.5%")),
       cn_peaks=c("E041","E029","E050")),
  list(locus="SV000060661_A1", gene="PDE1C", short="PDE1C",
       te="LINE/CR1 (CR1-X1) 88 bp DEL",
       env="wind_coldest", env_en="Coldest-Quarter Wind Speed wind_coldest (m/s)", sign=+1, chrom="2", pos=48143787, alt_col="#0F766E",
       arcs=list(list(p1=c(-74.0,40.5), p2=c(86.9,29.1), lbl="11,998 km | PC=0.58\nNA 46.9% vs NC 21.9% / Tibet 14.7%")),
       cn_peaks=c("E015","E062","E013")),
  list(locus="SV000034200_A1", gene="STARD13", short="STARD13",
       te="LINE/CR1 (CR1_GG) 1,359 bp INS",
       env="srad_wettest", env_en="Wettest-Quarter Solar Rad. srad_wettest (W/m^2)", sign=-1, chrom="1", pos=173902234, alt_col="#2563EB",
       arcs=list(list(p1=c(-74.0,40.5), p2=c(99.7,29.1), lbl="12,233 km | PC=0.55\nNA 41.4% vs Tibet 9.6% / YG 8.4%")),
       cn_peaks=c("E050","E029","E031"))
)

load_module1_tables <- function() {
  list(
    groups  = fread(file.path(DATA_DIR, "groups_84_module1.tsv")),
    ind     = fread(file.path(DATA_DIR, "individuals_1505_module1.tsv")),
    rda_m   = fread(file.path(DATA_DIR, "rda_66082_manhattan.tsv.gz"), colClasses = list(character = "chrom")),
    rda_arr = fread(file.path(DATA_DIR, "rda_arrows.tsv")),
    rda_ax  = fread(file.path(DATA_DIR, "rda_axes.tsv")),
    rda_sc  = fread(file.path(DATA_DIR, "rda_site_scores_1505.tsv")),
    reg_ld  = fread(file.path(DATA_DIR, "module1_regional_ld_and_assoc.tsv"), colClasses = list(character = "chrom")),
    env35   = fread(file.path(DATA_DIR, "module1_35env_lfmm_gls.tsv")),
    gtf     = fread(file.path(DATA_DIR, "module1_gtf_genes.tsv"), colClasses = list(character = "chrom")),
    m29     = fread(file.path(DELIV_DIR, "tev29_full_annotated_table.tsv"), colClasses = list(character = "chrom")),
    rcp     = fread(file.path(DELIV_DIR, "region_climate_profiles.tsv"))
  )
}

save_plot_both <- function(plot_obj, stem, width, height, dpi = 300) {
  png_path <- file.path(OUT_DIR, paste0(stem, ".png"))
  pdf_path <- file.path(OUT_DIR, paste0(stem, ".pdf"))
  ggsave(png_path, plot = plot_obj, width = width, height = height, dpi = dpi, bg = "white")
  ggsave(pdf_path, plot = plot_obj, width = width, height = height, device = cairo_pdf, bg = "white")
  message(sprintf("[OK] Saved %s.png & .pdf", stem))
}
