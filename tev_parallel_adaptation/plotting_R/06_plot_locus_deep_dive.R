#!/usr/bin/env Rscript
# ==============================================================================
# 06_plot_locus_deep_dive.R
# FigM1_06–12: Full-Page 7-Panel Candidate Deep-Dive Plates (SV-GEA-workflow Fig. 4)
# Usage:
#   Rscript 06_plot_locus_deep_dive.R              # Render all 7 Module 1 loci
#   Rscript 06_plot_locus_deep_dive.R SOX5         # Render single locus by gene or SV ID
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
if (!exists("build_single_world_pie_panel", mode = "function")) {
  source(file.path(.m1_script_dir(), "02_plot_global_pie_maps.R"))
}
if (!exists("build_single_china_pie_panel", mode = "function")) {
  source(file.path(.m1_script_dir(), "03_plot_china_detail_maps.R"))
}

plot_single_locus_deep_dive_R <- function(assets, tabs, fig_num, sp) {
  loc <- sp$locus
  env <- sp$env
  af_col <- paste0(loc, "_af")
  n_col  <- paste0(loc, "_n")

  g      <- as.data.frame(tabs$groups)
  ind    <- as.data.frame(tabs$ind)
  reg_ld <- as.data.frame(tabs$reg_ld)
  env35  <- as.data.frame(tabs$env35)
  gtf    <- as.data.frame(tabs$gtf)
  m29    <- as.data.frame(tabs$m29)
  rcp    <- as.data.frame(tabs$rcp)

  row29 <- m29[m29$locus == loc, ][1, ]

  # --- Panel A: Global Pie Map + Geodesic Arcs ---
  p_a <- build_single_world_pie_panel(assets, g, m29, sp, panel_letter = "A", show_full_lbl = TRUE) +
    labs(title = sprintf("(A) Global Allele-Frequency Pie Map & Convergence Arc (84 Groups / 1,505 Birds; Global AF = %.1f%%)", row29$AF_pct))

  # --- Panel B: China & Plateau Detail Map ---
  p_b <- build_single_china_pie_panel(assets, g, sp, panel_letter = "B") +
    labs(title = "(B) China & Plateau Provincial Zoom", y = NULL)

  # --- Panel C: 84-Group Climate-Frequency Gradient ---
  vg <- g[!is.na(g[[af_col]]) & g$region %in% MAJOR_9, ]
  vg$af_pct <- vg[[af_col]] * 100
  vg$reg_en <- factor(unname(REG_EN_SHORT[vg$region]), levels = names(REG_COLORS_EN))
  ct <- cor.test(vg[[env]], vg$af_pct)
  stat_txt <- sprintf("84-group r = %+.2f (P = %.1e)\nPartial RDA r = %+.2f, z = %.2f",
                      ct$estimate, ct$p.value, row29$signed_r_best_env, row29$z)

  p_c <- ggplot(vg, aes(x = .data[[env]], y = af_pct)) +
    geom_smooth(method = "lm", se = FALSE, color = "#111827", linetype = "dashed", linewidth = 0.7) +
    geom_point(aes(fill = reg_en, size = .data[[n_col]]), shape = 21, color = "#1E293B", stroke = 0.4, alpha = 0.88) +
    scale_fill_manual(values = REG_COLORS_EN, name = NULL) +
    scale_size_continuous(range = c(1.8, 5.4), guide = "none") +
    annotate("label", x = Inf, y = Inf, label = stat_txt, hjust = 1.04, vjust = 1.12,
             size = 2.45, fontface = "bold", fill = "#F8FAFC", color = "#0F172A", label.size = 0.3, family = FIG_FONT) +
    coord_cartesian(ylim = c(-3, min(105, max(vg$af_pct, na.rm = TRUE) * 1.18 + 6))) +
    labs(title = "(C) Climate-Frequency Gradient Across 84 Groups",
         x = sp$env_en, y = "Population ALT Frequency (%)") +
    theme_m1(base_size = 8.4) +
    theme(legend.position = "bottom", legend.text = element_text(size = 6.5)) +
    guides(fill = guide_legend(nrow = 2, override.aes = list(size = 2.2)))

  # --- Panel D: SV PCA Carrier Distribution ---
  g0 <- ind[!is.na(ind[[loc]]) & ind[[loc]] == 0, ]
  g1 <- ind[!is.na(ind[[loc]]) & ind[[loc]] == 1, ]
  g2 <- ind[!is.na(ind[[loc]]) & ind[[loc]] == 2, ]
  p_d <- ggplot() +
    geom_point(data = g0, aes(x = PC1, y = PC2, color = "0/0"), size = 0.9, alpha = 0.55) +
    geom_point(data = g1, aes(x = PC1, y = PC2, color = "0/1"), size = 1.6, alpha = 0.85) +
    geom_point(data = g2, aes(x = PC1, y = PC2, color = "1/1"), size = 2.2, alpha = 0.95) +
    scale_color_manual(
      values = c("0/0" = "#CBD5E1", "0/1" = "#F59E0B", "1/1" = sp$alt_col),
      labels = c(sprintf("0/0 (%d)", nrow(g0)), sprintf("0/1 (%d)", nrow(g1)), sprintf("1/1 (%d)", nrow(g2))),
      name = NULL
    ) +
    labs(title = "(D) SV PCA Carrier Lineage Distribution", x = "SV PC1", y = "SV PC2") +
    theme_m1(base_size = 8.4) +
    theme(legend.position = c(0.18, 0.20), legend.text = element_text(size = 7.0))

  # --- Panel E: 9-Major-Region AF Bar Chart (Colored by Climate Concordance) ---
  z_col <- paste0(env, "_z")
  reg_bar <- lapply(MAJOR_9, function(rg) {
    sg <- g[g$region == rg, ]
    tn <- sum(sg[[n_col]], na.rm = TRUE)
    ta <- sum(ifelse(is.na(sg[[af_col]]), 0, sg[[af_col]]) * 2 * sg[[n_col]], na.rm = TRUE)
    raf <- if (tn > 0) ta / (2 * tn) * 100 else 0
    zc <- rcp[[z_col]][rcp$region == rg][1]
    data.frame(
      reg_lbl = sprintf("%s (%+.1f)", unname(REG_EN_SHORT[rg]), zc),
      af_pct = raf,
      concord = (zc * sp$sign) > 0
    )
  }) %>% bind_rows()
  reg_bar$reg_lbl <- factor(reg_bar$reg_lbl, levels = rev(reg_bar$reg_lbl))

  p_e <- ggplot(reg_bar, aes(x = af_pct, y = reg_lbl, fill = concord)) +
    geom_col(color = "#1E293B", linewidth = 0.3) +
    geom_text(aes(label = sprintf("%.1f%%", af_pct)), hjust = -0.15, size = 2.45, fontface = "bold", family = FIG_FONT) +
    scale_fill_manual(values = c("TRUE" = sp$alt_col, "FALSE" = "#94A3B8"), guide = "none") +
    scale_x_continuous(limits = c(0, max(reg_bar$af_pct, 10) * 1.26), expand = c(0, 0)) +
    labs(title = "(E) 9-Region AF (Colored = Climate-Concordant; Z in parens)",
         x = "Regional Allele Frequency (%)", y = NULL) +
    theme_m1(base_size = 8.3) +
    theme(panel.grid.major.y = element_blank())

  # --- Panel F: Regional +-350 kb Manhattan + Dosage LD r^2 + Ensembl GRCg7b Gene Track ---
  pos_mb <- sp$pos / 1e6
  nb <- reg_ld[reg_ld$focal_locus == loc & !is.na(reg_ld$rda_max_z), ]
  nb$pos_mb <- nb$pos / 1e6
  nb$r2_val <- ifelse(is.na(nb$r2), 0, nb$r2)
  nb <- nb[nb$pos_mb >= pos_mb - 0.35 & nb$pos_mb <= pos_mb + 0.35, ]
  f_row <- nb[nb$neighbor_locus == loc, ]

  p_f1 <- ggplot() +
    geom_vline(xintercept = pos_mb, color = "#DC2626", linetype = "dashed", linewidth = 0.6) +
    geom_hline(yintercept = 3.0, color = "#64748B", linetype = "dotted", linewidth = 0.5) +
    geom_point(data = nb, aes(x = pos_mb, y = rda_max_z, fill = r2_val),
               shape = 21, color = "#1E293B", size = 2.2, stroke = 0.3) +
    geom_point(data = f_row, aes(x = pos_mb, y = rda_max_z),
               shape = 23, fill = "#DC2626", color = "black", size = 3.8, stroke = 0.7) +
    scale_fill_viridis_c(option = "plasma", direction = -1, limits = c(0, 1), name = expression("LD "*r^2)) +
    coord_cartesian(xlim = c(pos_mb - 0.35, pos_mb + 0.35), ylim = c(0, max(nb$rda_max_z, 4.6) * 1.18)) +
    labs(title = sprintf("(F) Chr%s Regional Partial RDA Peak, Pairwise LD & Ensembl GRCg7b Genes (+/-350 kb)", sp$chrom),
         x = NULL, y = "Partial RDA |z|") +
    theme_m1(base_size = 8.4) +
    theme(
      axis.text.x = element_blank(), axis.ticks.x = element_blank(),
      legend.position = c(0.14, 0.82), legend.direction = "horizontal",
      legend.key.width = unit(0.65, "cm"), legend.key.height = unit(0.22, "cm"),
      legend.title = element_text(size = 7.2, face = "bold"), legend.text = element_text(size = 6.5)
    )

  # Ensembl GRCg7b Gene & Exon Track
  g_loc <- gtf[gtf$focal_locus == loc, ]
  genes_only <- g_loc[g_loc$feature == "gene", ]
  genes_only <- genes_only[!duplicated(genes_only$gene_id), ]
  genes_only <- genes_only[genes_only$end / 1e6 >= pos_mb - 0.35 & genes_only$start / 1e6 <= pos_mb + 0.35, ]
  genes_only <- genes_only[order(genes_only$start), ]
  dense_mode <- nrow(genes_only) > 10
  if (dense_mode) genes_only <- genes_only[genes_only$biotype == "protein_coding", ]

  exons_only <- g_loc[g_loc$feature == "exon", ]
  lanes <- numeric(0)
  gene_segs <- list(); exon_rects <- list(); gene_lbls <- list()
  for (ri in seq_len(nrow(genes_only))) {
    gr <- genes_only[ri, ]
    gs_mb <- gr$start / 1e6; ge_mb <- gr$end / 1e6
    li <- 1
    while (li <= length(lanes) && lanes[li] > gs_mb - 0.055) li <- li + 1
    if (li > 4) next
    lanes[li] <- ge_mb
    y_l <- -(li - 1) * 1.05
    is_pc <- gr$biotype == "protein_coding"
    col_g <- if (is_pc) "#1D4ED8" else "#64748B"
    gene_segs[[ri]] <- data.frame(x1 = max(gs_mb, pos_mb - 0.35), x2 = min(ge_mb, pos_mb + 0.35), y = y_l, col = col_g, lw = if (is_pc) 0.8 else 0.5)
    ex_g <- exons_only[exons_only$gene_id == gr$gene_id, ]
    if (nrow(ex_g) > 0) {
      ex_g <- ex_g[ex_g$end / 1e6 >= pos_mb - 0.35 & ex_g$start / 1e6 <= pos_mb + 0.35, ]
      if (nrow(ex_g) > 0) {
        exon_rects[[ri]] <- data.frame(
          xmin = pmax(ex_g$start / 1e6, pos_mb - 0.35),
          xmax = pmin(ex_g$end / 1e6, pos_mb + 0.35) + 0.0015,
          ymin = y_l - 0.22, ymax = y_l + 0.22, col = col_g
        )
      }
    }
    gn <- if (grepl("^ENSGALG", gr$gene_name)) paste0("lnc:", substr(gr$gene_name, nchar(gr$gene_name) - 4, nchar(gr$gene_name))) else gr$gene_name
    arr <- if (gr$strand == "+") " ->" else " <-"
    xm <- 0.5 * (max(gs_mb, pos_mb - 0.34) + min(ge_mb, pos_mb + 0.34))
    gene_lbls[[ri]] <- data.frame(x = xm, y = y_l + 0.28, lbl = paste0(gn, arr), col = col_g, face = if (is_pc) "bold" else "plain")
  }
  seg_df <- bind_rows(gene_segs); ex_df <- bind_rows(exon_rects); lbl_df <- bind_rows(gene_lbls)

  p_f2 <- ggplot() +
    geom_vline(xintercept = pos_mb, color = "#DC2626", linetype = "dashed", linewidth = 0.6) +
    {if (nrow(seg_df) > 0) geom_segment(data = seg_df, aes(x = x1, xend = x2, y = y, yend = y), color = seg_df$col, linewidth = seg_df$lw)} +
    {if (nrow(ex_df) > 0)  geom_rect(data = ex_df, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax), fill = ex_df$col)} +
    {if (nrow(lbl_df) > 0) geom_text(data = lbl_df, aes(x = x, y = y, label = lbl), color = lbl_df$col, fontface = lbl_df$face, size = 2.25, vjust = 0, family = FIG_FONT)} +
    coord_cartesian(xlim = c(pos_mb - 0.35, pos_mb + 0.35), ylim = c(-max(length(lanes), 2) * 1.05 + 0.15, 0.95)) +
    labs(x = sprintf("Chr %s Position (Mb; Centered at %s +/-350 kb)", sp$chrom, loc), y = NULL) +
    theme_m1(base_size = 8.2) +
    theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), panel.grid = element_blank())

  p_f <- p_f1 / p_f2 + plot_layout(heights = c(2.0, 1.05))

  # --- Panel G: Top-8 Climate Factors LFMM2_GC Forest Plot ---
  l_loc <- env35[env35$method == "LFMM2_GC" & env35$locus == loc & !is.na(env35$p) & !is.na(env35$beta), ]
  top_e <- l_loc[order(l_loc$p), ][seq_len(min(8, nrow(l_loc))), ]
  top_e <- top_e[order(top_e$beta), ]
  top_e$env_lbl <- factor(sprintf("%s (p=%.1e)", top_e$environment, top_e$p),
                          levels = sprintf("%s (p=%.1e)", top_e$environment, top_e$p))
  top_e$is_focal <- top_e$environment == env

  p_g <- ggplot(top_e, aes(x = beta, y = env_lbl, color = is_focal)) +
    geom_vline(xintercept = 0, color = "#64748B", linetype = "dotted", linewidth = 0.6) +
    geom_errorbarh(aes(xmin = ci95_lo, xmax = ci95_hi), height = 0.25, linewidth = 0.65) +
    geom_point(size = 2.3) +
    scale_color_manual(values = c("TRUE" = sp$alt_col, "FALSE" = "#276493"), guide = "none") +
    labs(title = "(G) Top-8 Climate Factors LFMM2_GC Effects",
         x = "LFMM2_GC Beta +/- 95% CI (per Env SD)", y = NULL) +
    theme_m1(base_size = 8.2)

  # Assemble 3-row publication plate
  row1 <- (p_a + p_b) + plot_layout(widths = c(2.05, 1.0))
  row2 <- (p_c + p_d + p_e) + plot_layout(widths = c(1.25, 1.0, 1.0))
  row3 <- (p_f | p_g) + plot_layout(widths = c(2.05, 1.0))

  final_p <- (row1 / row2 / row3) +
    plot_layout(heights = c(1.22, 1.05, 1.02)) +
    plot_annotation(
      title = sprintf("%s | %s  •  %s  •  Lead Climate: %s (Trans-Continental Parallel Adaptation Plate)",
                      loc, sp$gene, sp$te, env),
      theme = theme(plot.title = element_text(family = FIG_FONT, face = "bold", size = 12.0, hjust = 0.5))
    )

  stem <- sprintf("FigM1_%02d_locus_%s_%s_R", fig_num, sp$short, loc)
  save_plot_both(final_p, stem, width = 15.8, height = 11.2)
  invisible(final_p)
}

if (sys.nframe() == 0) {
  args <- commandArgs(trailingOnly = TRUE)
  assets <- load_basemap_assets()
  tabs <- load_module1_tables()
  if (length(args) >= 1) {
    q <- args[1]
    hit <- which(sapply(M1_SPECS, function(s) tolower(s$short) == tolower(q) || tolower(s$locus) == tolower(q)))
    if (length(hit) == 0) stop("Unknown locus/gene: ", q, ". Choose one of: ", paste(sapply(M1_SPECS, `[[`, "short"), collapse = ", "))
    for (idx in hit) plot_single_locus_deep_dive_R(assets, tabs, idx + 5, M1_SPECS[[idx]])
  } else {
    for (idx in seq_along(M1_SPECS)) {
      plot_single_locus_deep_dive_R(assets, tabs, idx + 5, M1_SPECS[[idx]])
    }
  }
}
