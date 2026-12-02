# 论文图组、示范论文和阶段汇报

论文和汇报使用[现行 Fig. 1–4](../figures_current/)。Fig. 1–2 描述冻结 GEA 样本与环境。Fig. 3–4 为 1,505 只的 Chr1:1–10 Mb pilot。补充 QC 图使用 1,523 只分型审核保留个体，其中 1,518 只有气候代理。地图只落有已记录代理点的位置。地图编号贯穿中外地图和品种名录，一点多品种时使用并列编号。详细读图时可直接查 [编号、英文名、点位和只数](../figures/supplement/publication/panels/map_key.tsv)；来自登记表的中文名称和英文显示名见[登记对照](../figures/supplement/publication/panels/breed_registry.tsv)。84 个最终分析环境组不同于用于全体概述的所有已审核代理点。

补充的[英文全名地图集](../figures/supplement/publication/atlas/)用五张带引线的放大图标记全部有坐标的品种—代理点组合。跨图分配见[地图集索引](../figures/supplement/publication/atlas/named_atlas_index.tsv)。

## 展示分类

按明确登记品种组织地区分类。地区类别是展示口径，区分华南、华中、华北、华东、西南、西北、东北及青藏高原。选育和标准品种类别包括白来航 43、白洛克 34、洛岛红 31、Cornish 5；另有未补全正式品种名的登记代码 404 只，保留代码参与统计。展示分类不用于定义环境分组，没有为这些代码补造地理或品种证据。底图由 Natural Earth 提供。可依台账证据更新[品种字典](inputs/breed_names.tsv)，然后重绘。

| 主题 | 单图内容 | 文件夹示例 |
| --- | --- | --- |
| 队列与地理 | 入组、分类数量、世界、中国与邻近区域、品种名录 | [品种分类数量](../figures/supplement/publication/panels/02_categories/) · [中国代理点](../figures/supplement/publication/panels/04_china/) |
| 环境与结构诊断 | 气候分布、相关、SV PCA、位点可用性、VIF | [SV PCA](../figures/supplement/publication/panels/08_pca/) |
| 单变量与潜因子 | 偏秩、LFMM2、Q–Q、K 敏感性、单／联合模型 | [LFMM2 扫描](../figures/supplement/publication/panels/12_lfmm/) |
| 多变量与证据交集 | RDA 排序、整体置换、轴门控、可检验分母 | [RDA 排序](../figures/supplement/publication/panels/16_rda/) |
| 空间预测 | 核岭、留出预测、空间区块、随机森林 | [核岭预测](../figures/supplement/publication/panels/20_ml/) |

[23 张独立图](../figures/supplement/publication/panels/)与[5 张命名地图](../figures/supplement/publication/atlas/)按 **一图一文件夹** 保存。每个图文件夹包含同名 `PNG`、`SVG`、`PDF` 和 `plot.R`。品种及环境组对照表可从图集根目录打开。

### 入口和文件接口

```bash
bash extended/start.sh runs/extended_pc3 final_panel_pilot/results --pc 3 --forest
bash status.sh runs/extended_pc3
bash publication/render_all.sh final_panel_pilot/results runs/extended_pc3 runs/publication
```

直接复建随附的实测样例时，使用 `bash publication/render_all.sh final_panel_pilot/results figures/supplement/publication/extension runs/publication`。该目录保留样例渲染所需的扩展结果、空间留出预测和敏感性依据。

只重画某张独立图时，在命令末尾加上图的 ID。

```bash
bash publication/render_panels.sh final_panel_pilot/results figures/supplement/publication/extension runs/single 02_categories
bash publication/render_atlas.sh figures/supplement/publication/panels/map_key.tsv runs/single 04_east_south_named
```

每个图的 `plot.R` 保存对应绘图函数。面板共用 [R 输入、主题和输出设置](scripts/plots.R)，命名地图共用 [R 地图绘制函数](scripts/labeled_atlas.R)。R 依赖 jsonlite 和 Cairo，使用 `SV_RSCRIPT` 可指定解释器。图中文字使用英文。

`SV_FIGURE_PC` 默认 3，与扩展结果的 PC 必须一致。`SV_FIGURE_ENVIRONMENT` 默认 bio3。新面板可通过 `SV_FIGURE_COHORT` 指定含 `environment_audit/retained_sample_alignment.tsv` 的目录。

### 论文和汇报

- [英文示范稿 DOCX](manuscript/manuscript_en.docx)与[英文 Markdown 源](manuscript/manuscript_en.md)插入现行主图和独立编号的补充图，采用 *Poultry Science* 原创论文的组织方式。全文保留作者、伦理、资助和数据登陆号等待填字段。[期刊作者指南](https://www.poultryscience.org/viewdocument/poultry-science-guide-for-authors)
- [示范论文参考文献](manuscript/references/README.md)汇总正文引用与本地阅读库，并附 DOI、BibTeX 和逐篇许可。
- [中文阶段汇报 PPTX](slides/phase_report_zh.pptx)使用现行主图、选定补充诊断和五张 QC 英文全名地图。可修改[汇报源文本](slides/phase_report_zh.md)或[生成脚本](scripts/slides.py)。
- 替换文稿引用的示例图后运行 `bash publication/build_documents.sh`，使用 Pandoc 重建 Word，并由 Python 的 python-pptx 重建 16:9 PowerPoint。替换图时同步更新摘要、统计值、方法设置和图注。结果稿当前对应 10 Mb，正式全范围结果仍待运行。

### 构图来源

采用先介绍队列与地域，再展示数据与结构，随后依次汇报关联、证据汇集和空间预测的顺序。世界／中国双地图参考项目本地地图构图和用户 Figures 与 figures1123 的双地图、结构与证据模板。地区和多方法图分别参考鸡的群体资源研究与多模型 GEA 论文。区域代表坐标的地图说明遵循本项目审核口径。[Figures 仓库](https://github.com/issacjohn9955-max/Figures) · [figures1123](https://github.com/issacjohn9955-max/figures1123) · [Genomics-Figure-Styles](https://github.com/1577377232/Genomics-Figure-Styles) · [Wang et al.](https://doi.org/10.1038/s41422-020-0349-y) · [Zhao et al.](https://doi.org/10.1186/s12711-025-00989-9) · [Forester et al.](https://doi.org/10.1111/mec.14584) · [Roberts et al.](https://doi.org/10.1111/ecog.02881) · [Natural Earth](https://www.naturalearthdata.com/about/terms-of-use/)
