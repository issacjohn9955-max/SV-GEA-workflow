# TEV29 气候适应与跨洲平行演化——样例报告、PDF 图集与明细表目录

本目录归档了基于冻结 **1,505 只鸡 × 66,082 个 SV** 全基因组个体级偏 RDA（`PC1–PC5` 条件化、`VIF < 5` 筛选 7 个非共线气候/地形变量）与 `LFMM2_GC ∩ TEV190` 交集（**`TEV29`**）产出的全部核心参考交付物，供研究者审阅及 AI Agent 作为标准模板直接复现。

---

## 样例交付物清单

| 文件 | 格式 / 大小 | 核心内容与用途 | 对应复现脚本 |
| :--- | :---: | :--- | :--- |
| [`Module1_跨洲平行适应7位点_中文专业解析与R英文图集_20261210.pdf`](Module1_跨洲平行适应7位点_中文专业解析与R英文图集_20261210.pdf) | PDF (12 MB, 14 页) | **主推参考模板**：完整中文专业深度解析 + 纯 R 工作流使用说明 + 12 张全英文 SCI 风格 R 图件（气候地图、全球/中国饼图、偏 RDA/曼哈顿图、SV PCA、7 个明星位点 7 面板图） | `tev_parallel_adaptation/plotting_R/run_all_module1.R` + `plotting_py/build_module1_R_english_pdf.py` |
| [`Module1_跨洲平行适应7位点完整图谱与地图集_20261209.pdf`](Module1_跨洲平行适应7位点完整图谱与地图集_20261209.pdf) | PDF (13 MB, 13 页) | Python/Matplotlib 等价横版地图集与单基因深挖图谱 | `tev_parallel_adaptation/plotting_py/plot_module1_suite.py` + `build_module1_atlas_pdf.py` |
| [`TEV29_跨区域平行富集与气候趋同专题分析报告_20261209.pdf`](TEV29_跨区域平行富集与气候趋同专题分析报告_20261209.pdf) | PDF (1.7 MB, 4 页) | 29 个 TEV 在全球 11 地理气候大区的平行富集与气候同向性分类（`A1`/`A2`/`B`/`C`/`D` 五类）专题报告，含 9 大区频率热图与 6 位点平行趋同对比图 | `tev_parallel_adaptation/analysis/analyze_tev_parallel_regions.py` + `plotting_py/build_parallel_charts.py` + `build_parallel_pdf.py` |
| [`TEV29_气候适应转座子结构变异详细专业解析报告_20261209.pdf`](TEV29_气候适应转座子结构变异详细专业解析报告_20261209.pdf) | PDF (1.2 MB) | `TEV29` 全部 29 个位点的转座子类型、长度、邻近基因、生态机制、QC 分级（含 3 个 QC 警示位点说明）及全量 `RSV_INT` 逆转录病毒插入专题解析 | `tev_parallel_adaptation/plotting_py/build_tev29_charts_excel_md.py` + `build_tev29_pdf.py` |
| [`TEV29_气候适应转座子结构变异详细专业解析报告_20261209.md`](TEV29_气候适应转座子结构变异详细专业解析报告_20261209.md) | Markdown (37 KB) | 上述 `TEV29` 完整解析报告的纯文本 Markdown 源码版，便于检索、引用与 Agent 直接解析 | `tev_parallel_adaptation/plotting_py/build_tev29_charts_excel_md.py` |
| [`TEV29_气候适应转座子结构变异明细表_20261209.xlsx`](TEV29_气候适应转座子结构变异明细表_20261209.xlsx) | Excel (25 KB) | `TEV29` 结构化多 Sheet 汇总明细表（含坐标、TE 家族、基因注释、RDA/LFMM 统计量、峰值群体与 QC 分级） | `tev_parallel_adaptation/plotting_py/build_tev29_charts_excel_md.py` |

---

## 核心数据与复用入口

- **可运行样例数据**：[`../../tev_parallel_adaptation/example_data/`](../../tev_parallel_adaptation/example_data/)（含 `groups_84_module1.tsv`、`individuals_1505_module1.tsv`、`rda_66082_manhattan.tsv.gz`、`tev29_full_annotated_table.tsv`、`tev29_parallel_region_enrichment.tsv`、`summary.json`、`enrichment_summary.tsv` 等全部轻量化汇总表）。
- **分析与绘图主指南**：[`../../tev_parallel_adaptation/README.md`](../../tev_parallel_adaptation/README.md)
- **AI Agent 复用手册**：[`../../tev_parallel_adaptation/AGENT_REUSE_GUIDE.md`](../../tev_parallel_adaptation/AGENT_REUSE_GUIDE.md)
