# AI Agent Reuse Guide (`tev_parallel_adaptation/`)

This document provides a structured contract so any AI coding agent (Codex, Antigravity, Claude Code, etc.) can clone `SV-GEA-workflow` and immediately **verify, reproduce, customize, or adapt** this TE-SV climate-adaptation analysis and publication-plotting pipeline to a new cohort, species, or candidate locus set.

---

## 1. Zero-Setup Verification (Run This First)

From the repository root:

```bash
chmod +x tev_parallel_adaptation/verify_workflow.sh
bash tev_parallel_adaptation/verify_workflow.sh /path/to/sv_gea_r/bin/Rscript
```

This checks:
1. Syntax compilation (`py_compile`) and CLI `--help` of all 10 Python scripts in `analysis/` and `plotting_py/`.
2. End-to-end execution of `build_tev29_charts_excel_md.py` and `build_parallel_charts.py` against bundled `example_data/` into a temporary directory.
3. End-to-end Pure-R rendering (`plotting_R/run_all_module1.R ... SOX5`) producing `FigM1_06_locus_SOX5_SV000026536_A1_R.png` + `.pdf` using the repo's bundled GIS basemaps (`figures/shared/assets/`).

---

## 2. Exact Input Data Contract (`example_data/`)

Every file in `tev_parallel_adaptation/example_data/` uses pseudonymous IDs (`P0001..P1505` for individuals, `E001..E093` for environmental groups) and serves as the exact schema template for new projects:

| File | Required Columns / Purpose | Consumed By |
| :--- | :--- | :--- |
| `groups_84_module1.tsv` | `group`, `lon`, `lat`, `elev`, `block`, `n_samples`, `region`, climate columns (`bio1`, `bio7`, `bio18`, `bio19`, `vapr_driest`, `srad_wettest`, `wind_coldest`), `PC1..PC5`, and per-locus `<LOCUS>_{n,af,hom,het}` | `plotting_R/01..03,06`, `plotting_py/plot_module1_suite.py` |
| `individuals_1505_module1.tsv` | `id`, `group`, `region`, `PC1..PC5`, `lon`, `lat`, climate columns, and per-locus individual dosages (`0/1/2` or `NA`) | `plotting_R/05,06`, `plotting_py/plot_module1_suite.py` |
| `rda_66082_manhattan.tsv.gz` | Genome-wide partial RDA scan: `locus`, `chrom`, `pos`, `z_max`, `best_env`, `r_best`, `is_rda590`, `is_tev29`, `is_m1` | `plotting_R/04`, `plotting_py/plot_module1_suite.py` |
| `rda_axes.tsv`, `rda_arrows.tsv`, `rda_site_scores_1505.tsv` | Constrained ordination eigenvalues/p-values, environmental biplot arrows, and individual RDA scores | `plotting_R/04`, `plotting_py/plot_module1_suite.py` |
| `module1_regional_ld_and_assoc.tsv` | `±1 Mb` flanking window SV association & pairwise LD (`r2`) around each focal locus | `plotting_R/06`, `plotting_py/plot_module1_suite.py` |
| `module1_35env_lfmm_gls.tsv` | Multi-environment LFMM2_GC `-log10(p)` / GLS evidence matrix across 35 WorldClim factors | `plotting_R/04,06`, `plotting_py/plot_module1_suite.py` |
| `module1_gtf_genes.tsv` | Pre-extracted gene/exon intervals in `±250 kb` around each focal locus | `plotting_R/06`, `plotting_py/plot_module1_suite.py` |
| `tev29_full_annotated_table.tsv` | Master annotated candidate TEV table (`locus`, `chrom`, `pos`, `sv_type`, `sv_len_bp`, `superfamily`, `gene`, `best_env`, `signed_r`, `global_af_pct`, `qc_tier`, etc.) | `plotting_R/02,04,06`, `plotting_py/*` |
| `tev29_parallel_region_enrichment.tsv`, `tev29_region_af_matrix.tsv`, `region_climate_profiles.tsv` | Regional allele-frequency matrix, regional climate Z-scores, and `A1/A2/B/C/D` parallel enrichment classifications | `plotting_py/build_parallel_charts.py`, `build_parallel_pdf.py` |
| `summary.json`, `rda_variance_summary.tsv`, `per_env_rda_counts.tsv`, `enrichment_summary.tsv`, `rsv_all_in_tev190.tsv` | Machine-readable statistical summaries from `run_individual_partial_rda.py` | Downstream audits & report builders |

---

## 3. How to Adapt This Workflow to a New Cohort / Species / Locus Set

### Scenario 1: Add External Validation Populations (e.g., Ethiopian Plateau Chickens) to Module 1 Figures
1. Append the new population rows (with `lon`, `lat`, `elev`, `region`, climate values, `PC1..PC5`, and `<LOCUS>_{n,af,hom,het}`) to `groups_84_module1.tsv` and `individuals_1505_module1.tsv`.
2. In `plotting_R/00_config_and_helpers.R`, extend `MAJOR_9`, `REG_EN`, `REG_EN_SHORT`, and `REG_COLORS_EN` with the new region code/color, and add geodesic convergence arcs in `M1_SPECS` if needed.
3. Re-run `Rscript tev_parallel_adaptation/plotting_R/run_all_module1.R --data-dir <NEW_DATA_DIR> --out-dir <NEW_OUT_DIR> all`.

### Scenario 2: Plot a Different Set of Candidate Loci (Same Cohort)
1. Re-run `analysis/extract_module1_plot_data.py` after updating `M1_LOCI` to your target `(locus, gene_label, best_env, chrom, pos)` tuples.
2. Update `M1_SPECS` in `plotting_R/00_config_and_helpers.R` (or `M1_LOCI` in `plotting_py/plot_module1_suite.py`) with your target loci, colors, and regional peak annotations.
3. Run `Rscript tev_parallel_adaptation/plotting_R/run_all_module1.R --data-dir <NEW_DATA_DIR> --out-dir <NEW_OUT_DIR> all`.

### Scenario 3: Run Full-Genome Individual Partial RDA on a New SV/SNP Panel
1. Prepare `inputs.json` (same contract as `release_workflow/inputs.json`: individual metadata TSV with `id, group, block, PC1..PC5`, environment group TSV, marker catalog TSV, and `N × M` dosage `.npy` matrix) plus `eligibility.tsv.gz`.
2. Run:
   ```bash
   python3 tev_parallel_adaptation/analysis/run_individual_partial_rda.py \
     --repo-dir . --data-dir <PANEL_DIR> --prod-dir <PROD_DIR> \
     --out-dir <RDA_OUT_DIR> --skip-vegan-verify
   ```
   *(Remove `--skip-vegan-verify` when R `vegan` is available to verify bit-for-bit QR/SVD equivalence on a 500-locus subset.)*
3. Run `analysis/analyze_tev_parallel_regions.py` to classify regional parallel climate enrichment (`A1/A2/B/C/D`).

---

## 4. Known Pitfalls & Built-In Fixes (Do Not Regress)

1. **Conda `r-sf` `PROJ_DATA` / CRS lookup failure**:
   - `plotting_R/00_config_and_helpers.R` automatically sets `PROJ_LIB` / `PROJ_DATA` from `R.home()` and strips CRS via `sf::st_set_crs(..., NA)` + `coord_sf(..., datum = NA)` so GeoJSON basemaps render cleanly even when `Rscript` is called directly without `conda activate`.
2. **ReportLab Chinese PDF missing-glyph pitfall**:
   - `AR PL UMing CN` (`uming.ttc`) lacks Unicode `↔` (`U+2194`). Avoid `↔` in ReportLab PDF prose (use `vs` or `--` instead) and visually inspect rendered PDF pages via `pdftoppm -png -r 150`.
3. **GitHub / Repository Hygiene**:
   - Do **not** commit raw VCFs/BAMs/SRAs, un-pseudonymized sample IDs, or multi-hundred-MB PNG/PDF figure dumps into git. Commit only scripts, compact pseudonymous plotting tables (`example_data/`), and curated reference PDFs (`docs/tev_parallel_adaptation/`).
