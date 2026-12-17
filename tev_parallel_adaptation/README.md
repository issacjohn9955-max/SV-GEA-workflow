# Full-Genome Individual Partial RDA, TEV29 Annotation & Trans-Continental Parallel Adaptation Suite (`tev_parallel_adaptation`)

[中文说明](#中文说明) · [English Guide](#english-guide) · [AI Agent Reuse Playbook](AGENT_REUSE_GUIDE.md) · [Sample PDF & Markdown Deliverables](../docs/tev_parallel_adaptation/README.md)

---

## 中文说明

本模块汇总并开源了在冻结 **1,505 只鸡 × 66,082 个合格 SV（84 环境组 / 34 空间区块，GRCg7b）** 上完成的**全基因组个体级偏 RDA、高置信度气候适应转座子结构变异（`TEV29`）深度注释、跨区域平行富集与气候趋同分类，以及 Python + 纯 R 双套出版级可视化与 PDF 报告流水线**。

本目录已内嵌去敏后的轻量级真实样例数据（`example_data/`，约 4.4 MB，样本 ID 全部为 `P0001..P1505` / 组 ID `E001..E093`）并复用仓库自带的 Natural Earth + 中国行政区划矢量底图（`../figures/shared/assets/`），**其他研究者或 AI Agent 拉取仓库后，无需下载任何私有数据即可直接复现全部图表与下游报告，也可一键替换为自己的数据集运行。**

### 1. 模块目录结构

```text
tev_parallel_adaptation/
├── README.md                          # 本说明文档
├── AGENT_REUSE_GUIDE.md               # 面向 AI Agent 的端到端复用契约（输入格式、CLI、排错与扩展指南）
├── environment_r.yml                  # 纯 R 绘图环境 Conda 配置（ggplot2/sf/scatterpie/ggrepel/patchwork）
├── requirements_py.txt                # Python 分析、绘图与 PDF 排版依赖
├── verify_workflow.sh                 # 一键冒烟验收脚本（Python 语法 + CLI + 图表 + R 单基因实测）
├── analysis/                          # 核心统计分析代码（全部 CLI 参数化，无硬编码路径）
│   ├── run_individual_partial_rda.py  # 全基因组个体级偏 RDA（PC1–PC5 条件化、VIF<5、三层置换、Yuan 2026 口径）
│   ├── individual_partial_rda.sbatch  # HPC Slurm 提交模板
│   ├── analyze_tev_parallel_regions.py# 跨区域平行气候富集分类器（A1/A2/B/C/D 五类 + 气候同向性检验）
│   └── extract_module1_plot_data.py   # 从正式生产输出与 GTF 导出轻量化绘图数据表
├── plotting_R/                        # 100% 纯 R 英文出版级绘图流水线（对应全部 12 张 Module 1 图件）
│   ├── 00_config_and_helpers.R        # 路径自动解析、主题配色、GIS 底图加载、Conda PROJ_DATA 自适配
│   ├── 01_plot_climate_maps.R         # FigM1_01: 全球与中国气候驱动因子地图
│   ├── 02_plot_global_pie_maps.R      # FigM1_02: 7 大平行位点全球频率饼图与跨洲测地弧
│   ├── 03_plot_china_detail_maps.R    # FigM1_03: 中国及高原精细分布饼图 + 区域对比
│   ├── 04_plot_rda_manhattan_evidence.R # FigM1_04: 偏 RDA 双标图 + LFMM2 矩阵 + 66,082-SV 曼哈顿图
│   ├── 05_plot_pca_independence.R     # FigM1_05: 全基因组 SV PCA 携带者叠加（证明跨洲独立遗传背景）
│   ├── 06_plot_locus_deep_dive.R      # FigM1_06–12: 单基因 7 面板全景深度解析图（对标主流程 Fig. 4）
│   └── run_all_module1.R              # 一键主控脚本（支持 all / maps / rda_pca / 单基因名 & 自定义目录）
├── plotting_py/                       # 等价 Python 绘图与 ReportLab PDF 报告生成器
│   ├── plot_module1_suite.py          # 12 张 Module 1 Python 出版级图件一键渲染
│   ├── build_parallel_charts.py       # TEV29 9 大区频率热图 + 6 明星位点平行趋同图
│   ├── build_tev29_charts_excel_md.py # TEV29 汇总图 + Excel 明细表 + Markdown 报告生成器
│   ├── build_tev29_pdf.py             # TEV29 详细专业解析 PDF 编译器
│   ├── build_parallel_pdf.py          # 跨区域平行富集与气候趋同专题 PDF 编译器
│   ├── build_module1_atlas_pdf.py     # Module 1 横版 Python 地图集 PDF 编译器
│   └── build_module1_R_english_pdf.py # Module 1 中文专业解析 + R 英文图集 14 页 PDF 编译器
└── example_data/                      # 去敏真实样例输入数据（~4.4 MB，可直接复现所有绘图脚本）
```

配套的 **4 份样例 PDF、完整 Markdown 报告与 Excel 明细表** 归档于 [`../docs/tev_parallel_adaptation/`](../docs/tev_parallel_adaptation/README.md)。

---

### 2. 核心分析方法与关键结果快照

1. **全基因组个体级偏 RDA（`analysis/run_individual_partial_rda.py`）**：
   - 参考 Yuan et al. 2026 千鸡个体级偏 RDA 范式，对 `1,505` 个体 × `66,082` 合格 SV 拟合精确 QR/SVD 偏 RDA（经 500 位点子集与 R `vegan::rda` 逐比特核验一致）；
   - 条件矩阵：`PC1 + PC2 + PC3 + PC4 + PC5`（剥离 `7.96%` 群体结构方差）；
   - 环境变量：从 35 项 WorldClim 2.1 + 地形变量中按 `|r| < 0.7` 与 `VIF < 5` 筛选保留 **7 个非共线因子**（`bio7`, `vapr_driest`, `bio19`, `elev`, `srad_wettest`, `wind_coldest`, `bio18`，最大 `|r| = 0.657`，VIF `1.53–4.30`）；
   - 统计显著性：`R² = 1.475%`、`adj. R² = 1.053%`、`pseudo-F = 3.470`；三层置换检验全部显著（个体无约束 `p = 0.002`、84 组自由置换 `p = 0.002`、34 空间区块置换 `p = 0.006`）；`RDAdapt GIF = 0.877 (k=3) / 0.921 (k=7)`；
   - 多方法收敛：`yuan2026_sigInd_z3_r02`（`|z| ≥ 3` 且 `|r| ≥ 0.2`）检出 **590** 个候选 SV，显著富集于 `LFMM2_GC (871)`（交集 **135**，`17.36×`，`p = 4.84e-125`）与 `TEV190`（交集 **29**，`17.10×`，`p = 7.14e-27`），锁定 **`TEV29`**。
2. **跨区域平行富集与 `Module 1` 7 大跨洲平行位点（`analysis/analyze_tev_parallel_regions.py`）**：
   - 对 `TEV29` 按全球 11 个气候地理大区计算区域等位基因频率、Fisher 富集检验、地理距离（km）与 PCA 遗传距离，划分为 `A1`（强跨大区平行 `≥ 1,000 km` 且气候同向）、`A2`（跨区域平行 `≥ 700 km`）、`B`（连续气候带）、`C`（气候反向/疑似基因流）与 `D`（单区局限或 QC 警示）；
   - 聚焦 `Module 1` **7 个跨洲高寒/冷干/辐射风寒平行核心位点**：`SOX5`（`SV000026536_A1`, 7.5 kb `RSV_INT`）、`ELOVL4`（`SV000019070_A1`, 3.0 kb `ERV3`）、`HS3ST5`（`SV000018242_A1`）、`chr1:164.9Mb`（`SV000033590_A1`）、`PSMC3`（`SV000050372_A1`）、`PDE1C`（`SV000060661_A1`）与 `STARD13`（`SV000034200_A1`）。

---

### 3. 快速上手（拉取后即可复现）

#### A. 一键冒烟验证（Python + R）
```bash
bash tev_parallel_adaptation/verify_workflow.sh
```

#### B. 纯 R 英文出版级绘图流水线（推荐投稿使用）
```bash
# 1. 创建并激活 R 环境（仅需一次）
conda env create -f tev_parallel_adaptation/environment_r.yml
conda activate sv_gea_r

# 2. 基于仓库内嵌 example_data/ 一键渲染全部 12 张英文高清 PNG + 矢量 PDF
Rscript tev_parallel_adaptation/plotting_R/run_all_module1.R \
  --out-dir runs/module1_R_figs

# 3. 也可仅绘制子模块或单个基因
Rscript tev_parallel_adaptation/plotting_R/run_all_module1.R --out-dir runs/m1_test maps
Rscript tev_parallel_adaptation/plotting_R/run_all_module1.R --out-dir runs/m1_test rda_pca
Rscript tev_parallel_adaptation/plotting_R/run_all_module1.R --out-dir runs/m1_test SOX5
```

#### C. Python 绘图与 PDF 报告流水线
```bash
pip install -r tev_parallel_adaptation/requirements_py.txt

# 1. 绘制 TEV29 9 大区频率热图与 6 位点平行趋同图
python3 tev_parallel_adaptation/plotting_py/build_parallel_charts.py \
  --data-dir tev_parallel_adaptation/example_data \
  --out-dir runs/py_charts

# 2. 绘制全部 12 张 Module 1 Python 版图件（PNG + PDF）
python3 tev_parallel_adaptation/plotting_py/plot_module1_suite.py \
  --data-dir tev_parallel_adaptation/example_data \
  --assets-dir figures/shared/assets \
  --out-dir runs/py_module1_figs

# 3. 重新编译中文专业解析 + R 英文图集 14 页 PDF（需先产出 R 图件）
python3 tev_parallel_adaptation/plotting_py/build_module1_R_english_pdf.py \
  --fig-dir runs/module1_R_figs \
  --out-pdf runs/Module1_Chinese_Analysis_R_English_Atlas.pdf
```

#### D. 在新队列/完整面板上重跑上游个体级偏 RDA
```bash
python3 tev_parallel_adaptation/analysis/run_individual_partial_rda.py \
  --repo-dir . \
  --data-dir /path/to/final_panel_imputed_v1 \
  --prod-dir /path/to/production_pc5_k10_35env \
  --out-dir runs/individual_partial_rda
```
HPC Slurm 提交可直接使用 `tev_parallel_adaptation/analysis/individual_partial_rda.sbatch`。

---

## English Guide

This module packages the **full-genome individual-level partial RDA (`N = 1,505 × 66,082` SVs)**, **`TEV29` climate-adaptive transposable element structural variant annotation**, **cross-regional parallel climate enrichment classifier**, and **dual publication-grade plotting pipelines (100% Pure-R English SCI suite + equivalent Python/Matplotlib & ReportLab PDF suite)**.

All scripts are CLI-parameterized with zero hardcoded server paths and ship with compact pseudonymous real-data tables (`example_data/`, ~4.4 MB) plus shared Natural Earth / China GIS vectors (`../figures/shared/assets/`). Any researcher or AI agent can clone the repository and immediately run `bash tev_parallel_adaptation/verify_workflow.sh`, reproduce all 12 R/Python publication figures, or point `--data-dir` to a new cohort.

See [`AGENT_REUSE_GUIDE.md`](AGENT_REUSE_GUIDE.md) for the complete input schema contract, adaptation checklist, and troubleshooting notes, and [`../docs/tev_parallel_adaptation/README.md`](../docs/tev_parallel_adaptation/README.md) for all bundled sample PDFs, Markdown reports, and Excel tables.
