#!/usr/bin/env Rscript
# ==============================================================================
# 04_plot_rda_manhattan_evidence.R
# FigM1_04: Partial RDA Biplot + LFMM2_GC Evidence Matrix + 66,082-SV Manhattan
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

plot_fig4_rda_manhattan_R <- function(tabs) {
  rda_sc  <- as.data.frame(tabs$rda_sc)
  rda_arr <- as.data.frame(tabs$rda_arr)
  rda_ax  <- as.data.frame(tabs$rda_ax)
  rda_m   <- as.data.frame(tabs$rda_m)
  env35   <- as.data.frame(tabs$env35)
  m29     <- as.data.frame(tabs$m29)

  rda_sc$reg_en <- unname(REG_EN_SHORT[rda_sc$region])
  rda_sc_maj <- rda_sc[rda_sc$region %in% MAJOR_9, ]
  rda_sc_maj$reg_en <- factor(rda_sc_maj$reg_en, levels = names(REG_COLORS_EN))

  # --- Panel A: Individual Partial RDA Biplot ---
  scale_a <- 2.8
  rda_arr$xend <- rda_arr$RDA1 * scale_a
  rda_arr$yend <- rda_arr$RDA2 * scale_a
  rda_arr$is_m1 <- rda_arr$id %in% c("bio18", "srad_wettest", "wind_coldest")

  m1_loci <- sapply(M1_SPECS, `[[`, "locus")
  m1_genes <- setNames(sapply(M1_SPECS, `[[`, "short"), m1_loci)
  m1_cols  <- setNames(sapply(M1_SPECS, `[[`, "alt_col"), m1_loci)
  rda_m1 <- rda_m[rda_m$locus %in% m1_loci, ]
  sp_scale <- 2.55 / max(abs(c(rda_m1$RDA1, rda_m1$RDA2)), 1e-6)
  rda_m1$lx <- rda_m1$RDA1 * sp_scale
  rda_m1$ly <- rda_m1$RDA2 * sp_scale
  rda_m1$label <- m1_genes[rda_m1$locus]
  rda_m1$col   <- m1_cols[rda_m1$locus]

  p1_var <- rda_ax$prop_constrained[rda_ax$axis == "RDA1"] * 100
  p2_var <- rda_ax$prop_constrained[rda_ax$axis == "RDA2"] * 100

  p_a <- ggplot() +
    geom_hline(yintercept = 0, color = "#94A3B8", linetype = "dotted", linewidth = 0.45) +
    geom_vline(xintercept = 0, color = "#94A3B8", linetype = "dotted", linewidth = 0.45) +
    geom_point(data = rda_sc_maj, aes(x = RDA1, y = RDA2, color = reg_en), size = 1.1, alpha = 0.55) +
    scale_color_manual(values = REG_COLORS_EN, name = "Region") +
    geom_segment(data = rda_arr, aes(x = 0, y = 0, xend = xend, yend = yend),
                 color = ifelse(rda_arr$is_m1, "#B91C1C", "#334155"),
                 linewidth = ifelse(rda_arr$is_m1, 0.85, 0.55),
                 arrow = arrow(length = unit(0.16, "cm"), type = "closed")) +
    ggrepel::geom_text_repel(
      data = rda_arr, aes(x = xend * 1.12, y = yend * 1.12, label = id),
      color = ifelse(rda_arr$is_m1, "#B91C1C", "#334155"),
      fontface = ifelse(rda_arr$is_m1, "bold", "plain"), size = 2.7, family = FIG_FONT,
      box.padding = 0.45, seed = 99
    ) +
    geom_point(data = rda_m1, aes(x = lx, y = ly), shape = 23, size = 3.2,
               fill = rda_m1$col, color = "black", stroke = 0.6) +
    ggrepel::geom_label_repel(
      data = rda_m1, aes(x = lx, y = ly, label = label),
      size = 2.45, fontface = "bold", color = "#0F172A", fill = alpha("white", 0.92),
      label.padding = unit(0.13, "lines"), box.padding = 0.55,
      nudge_x = ifelse(rda_m1$label == "HS3ST5", 0.55, 0),
      nudge_y = ifelse(rda_m1$label == "HS3ST5", -0.35, 0),
      family = FIG_FONT, seed = 21
    ) +
    labs(
      title = "(A) Individual Partial RDA Biplot (N=1,505, Condition PC1-PC5)",
      x = sprintf("Partial RDA1 (%.1f%% constrained variance)", p1_var),
      y = sprintf("Partial RDA2 (%.1f%% constrained variance)", p2_var)
    ) +
    theme_m1(base_size = 8.6) +
    theme(legend.position = "bottom", legend.title = element_blank()) +
    guides(color = guide_legend(nrow = 2, override.aes = list(size = 2.3, alpha = 0.9)))

  # --- Panel B: Multi-Environment LFMM2_GC Evidence Matrix ---
  key_envs <- c("bio18","bio1","bio2","bio10","bio12","bio19","elev",
                "srad","srad_warmest","srad_wettest","srad_driest","vapr_driest","vapr_wettest","wind_coldest")
  l_sub <- env35[env35$method == "LFMM2_GC" & env35$environment %in% key_envs, ]
  l_sub$lp <- -log10(pmax(l_sub$p, 1e-20))
  row_lbls <- setNames(sapply(M1_SPECS, function(s) paste0(s$locus, "\n", s$short)), m1_loci)
  l_sub$row_lbl <- factor(row_lbls[l_sub$locus], levels = rev(unname(row_lbls)))
  l_sub$environment <- factor(l_sub$environment, levels = key_envs)

  p_b <- ggplot(l_sub, aes(x = environment, y = row_lbl, fill = pmin(lp, 8.5))) +
    geom_tile(color = "white", linewidth = 0.35) +
    geom_text(aes(label = ifelse(lp >= 1.3, sprintf("%.1f", lp), ""),
                  color = lp > 4.2, fontface = ifelse(lp >= 3.0, "bold", "plain")),
              size = 2.45, family = FIG_FONT) +
    scale_fill_viridis_c(option = "magma", direction = -1, limits = c(0, 8.5), name = expression(-log[10](P))) +
    scale_color_manual(values = c("FALSE" = "#111827", "TRUE" = "white"), guide = "none") +
    labs(title = expression(bold("(B) Multi-Environment LFMM2_GC Evidence Matrix (Values = ") * bold(-log[10](P)) * bold(", bold >= 3.0)")),
         x = NULL, y = NULL) +
    theme_m1(base_size = 8.5) +
    theme(axis.text.x = element_text(angle = 32, hjust = 1), panel.grid = element_blank())

  # --- Panel C: Full-Genome 66,082-SV Partial RDA Manhattan Plot ---
  rda_m <- rda_m[!is.na(rda_m$chrom) & !is.na(rda_m$position), ]
  chr_levels <- sort(unique(rda_m$chrom), method = "radix")
  num_ok <- suppressWarnings(!is.na(as.integer(chr_levels)))
  chr_levels <- c(chr_levels[num_ok][order(as.integer(chr_levels[num_ok]))], chr_levels[!num_ok])

  chr_info <- rda_m %>%
    group_by(chrom) %>%
    summarise(max_pos = max(position, na.rm = TRUE), .groups = "drop") %>%
    mutate(chrom = factor(chrom, levels = chr_levels)) %>%
    arrange(chrom) %>%
    mutate(offset = lag(cumsum(as.numeric(max_pos) + 4e6), default = 0),
           center = (offset + max_pos / 2) / 1e6,
           parity = (row_number() %% 2))

  rda_m <- rda_m %>%
    left_join(chr_info %>% mutate(chrom = as.character(chrom)), by = "chrom") %>%
    mutate(gx = (position + offset) / 1e6)

  tev29_set <- unique(m29$locus)
  rda_m$cat <- "Background SV"
  rda_m$cat[rda_m$max_abs_z_all >= 3.0 & rda_m$max_abs_r_env > 0.2] <- "RDA Candidate (n=590)"
  rda_m$cat[rda_m$locus %in% setdiff(tev29_set, m1_loci)] <- "Other Climate TEV (n=22)"
  rda_m$cat[rda_m$locus %in% m1_loci] <- "Module 1 Parallel TEV (n=7)"

  bg_df  <- rda_m[rda_m$cat == "Background SV", ]
  cnd_df <- rda_m[rda_m$cat == "RDA Candidate (n=590)", ]
  oth_df <- rda_m[rda_m$cat == "Other Climate TEV (n=22)", ]
  m1_df  <- rda_m[rda_m$cat == "Module 1 Parallel TEV (n=7)", ]
  m1_env <- setNames(sapply(M1_SPECS, `[[`, "env"), m1_loci)
  m1_df$lbl <- sprintf("%s (%s)", m1_genes[m1_df$locus], m1_env[m1_df$locus])

  keep_chrs <- c("1","2","3","4","5","6","7","8","9","10","11","12","14","16","18","20","23","26","30","39")
  ticks_df <- chr_info[as.character(chr_info$chrom) %in% keep_chrs, ]

  p_c <- ggplot() +
    geom_point(data = bg_df, aes(x = gx, y = max_abs_z_all, color = factor(parity)), size = 0.45, alpha = 0.6) +
    scale_color_manual(values = c("0" = "#CBD5E1", "1" = "#94A3B8"), guide = "none") +
    geom_point(data = cnd_df, aes(x = gx, y = max_abs_z_all), color = "#2563EB", size = 1.25, alpha = 0.72) +
    geom_point(data = oth_df, aes(x = gx, y = max_abs_z_all), shape = 22, fill = "#D97706", color = "black", size = 2.3, stroke = 0.4) +
    geom_point(data = m1_df,  aes(x = gx, y = max_abs_z_all), shape = 23, fill = "#DC2626", color = "black", size = 3.5, stroke = 0.65) +
    geom_hline(yintercept = 3.0, color = "#DC2626", linetype = "dashed", linewidth = 0.6) +
    ggrepel::geom_label_repel(
      data = m1_df, aes(x = gx, y = max_abs_z_all, label = lbl),
      size = 2.55, fontface = "bold", color = "#991B1B", fill = "#FEF2F2",
      segment.color = "#DC2626", segment.size = 0.45, box.padding = 0.5,
      nudge_y = 0.45, family = FIG_FONT, seed = 42
    ) +
    scale_x_continuous(breaks = ticks_df$center, labels = as.character(ticks_df$chrom), expand = c(0.01, 0.01)) +
    scale_y_continuous(limits = c(0, max(rda_m$max_abs_z_all, na.rm = TRUE) * 1.14), expand = c(0, 0)) +
    labs(
      title = "(C) Genome-Wide Partial RDA Manhattan Plot (66,082 SVs Across 39 Autosomes; Red Diamonds = Module 1 TEVs)",
      x = "GRCg7b Autosome (39 Chromosomes)",
      y = "Partial RDA Max |z|"
    ) +
    theme_m1(base_size = 8.6) +
    theme(panel.grid.major.x = element_blank())

  final_p <- ((p_a | p_b) + plot_layout(widths = c(1.05, 1.25))) / p_c +
    plot_layout(heights = c(1.15, 1.0)) +
    plot_annotation(
      title = "Module 1: Partial RDA Ordination, Multi-Environment LFMM2_GC Evidence & Genome-Wide Manhattan Scan",
      theme = theme(plot.title = element_text(family = FIG_FONT, face = "bold", size = 12.6, hjust = 0.5))
    )
  save_plot_both(final_p, "FigM1_04_partial_RDA_and_genome_manhattan_R", width = 15.5, height = 10.4)
  invisible(final_p)
}

if (sys.nframe() == 0) {
  tabs <- load_module1_tables()
  plot_fig4_rda_manhattan_R(tabs)
}
