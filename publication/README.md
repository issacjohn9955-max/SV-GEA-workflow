# 论文图组、示范论文和阶段汇报

本目录使用最终 1,505 只分析面板的 chr1:1–10 Mb 实测模型结果。**图 1 的构成分母为 1,523 只分型审核保留个体**，其中 1,518 只有气候代理，1,505 只进入关联和预测。地图只落有已记录代理点的位置。地图编号贯穿中外地图和品种名录，一点多品种时使用并列编号。详细读图时可直接查 [编号、英文名、点位和只数](examples/panels/map_key.tsv)；来自登记表的中文名称和英文显示名见[登记对照](examples/panels/breed_registry.tsv)。84 个最终分析环境组不同于用于全体概述的所有已审核代理点。

补充的[英文全名地图集](examples/atlas/)用五张带引线的放大图标记全部有坐标的品种—代理点组合。跨图分配见[地图集索引](examples/atlas/named_atlas_index.tsv)。

## 展示分类

按明确登记品种组织地区分类。地区类别是展示口径，区分华南、华中、华北、华东、西南、西北、东北及青藏高原。选育和标准品种类别包括白来航 43、白洛克 34、洛岛红 31、Cornish 5；另有未补全正式品种名的登记代码 404 只，保留代码参与统计。展示分类不用于定义环境分组，没有为这些代码补造地理或品种证据。底图由 Natural Earth 提供。可依台账证据更新[品种字典](inputs/breed_names.tsv)，然后重绘。

| 主图 | 逻辑与分图 | 输出 |
| --- | --- | --- |
| 1 队列构成和地理 | A 入组、B 分类数量、C 世界、D 中国与邻近地区、E 品种及编号 | [PNG](examples/main/Figure_01.png) · [SVG](examples/main/Figure_01.svg) · [PDF](examples/main/Figure_01.pdf) |
| 2 环境与结构诊断 | A 气候分布、B 相关、C SV PCA、D 位点可用率、E 共线性 | [PNG](examples/main/Figure_02.png) · [SVG](examples/main/Figure_02.svg) · [PDF](examples/main/Figure_02.pdf) |
| 3 单变量与潜因子 | A 偏秩扫描、B LFMM2 扫描、C Q–Q、D K 敏感性、E 单／联合对比 | [PNG](examples/main/Figure_03.png) · [SVG](examples/main/Figure_03.svg) · [PDF](examples/main/Figure_03.pdf) |
| 4 多变量与证据交集 | A RDA 排序、B 整体置换、C 轴门控、D 各方法可检验分母 | [PNG](examples/main/Figure_04.png) · [SVG](examples/main/Figure_04.svg) · [PDF](examples/main/Figure_04.pdf) |
| 5 空间预测 | A 核岭基准、B 留出预测、C 外层空间区块、D 随机森林 | [PNG](examples/main/Figure_05.png) · [SVG](examples/main/Figure_05.svg) · [PDF](examples/main/Figure_05.pdf) |

### 入口和文件接口

```bash
bash extended/start.sh runs/extended_pc3 final_panel_pilot/results --pc 3 --forest
bash status.sh runs/extended_pc3
bash publication/render_all.sh final_panel_pilot/results runs/extended_pc3 runs/publication
```

直接复建随附的实测样例时，使用 `bash publication/render_all.sh final_panel_pilot/results publication/examples/extension runs/publication`。该目录保留样例渲染所需的扩展结果、空间留出预测和敏感性依据。

也可分别执行 `bash publication/render_panels.sh RUN EXTENSION PANELS` 和 `bash publication/compose_figures.sh PANELS MAIN`。R 根据主流程和扩展结果生成所有分图，图中文字使用英文；合成器直接读取现有 SVG，按[分图清单](scripts/panel_registry.tsv)拼接矢量主图，并由同一 SVG 渲染 PNG 和 PDF。Ubuntu 依赖 R（含 jsonlite、Cairo）、Python 3、`python3-gi`、`python3-cairo`、`gir1.2-rsvg-2.0`。可用 `SV_RSCRIPT` 和 `SV_COMPOSE_PYTHON` 指定解释器。

`SV_FIGURE_PC` 默认 3，与扩展结果的 PC 必须一致。`SV_FIGURE_ENVIRONMENT` 默认 bio3。使用新面板时将其队列目录传入 `SV_FIGURE_COHORT`，该目录需包含 `environment_audit/retained_sample_alignment.tsv`。分图可单独改稿。主图使用改稿后的同名 SVG。需要改版时调整注册表的组别与顺序后再合成。

### 论文和汇报

- [英文示范稿 DOCX](manuscript/manuscript_en.docx)与[英文 Markdown 源](manuscript/manuscript_en.md)均插入五张实测示例主图，采用 *Poultry Science* 原创论文的组织方式。全文保留作者、伦理、资助和数据登陆号等待填字段。[期刊作者指南](https://www.poultryscience.org/viewdocument/poultry-science-guide-for-authors)
- [示范论文参考文献](manuscript/references/README.md)汇总正文引用与本地阅读库，并附 DOI、BibTeX 和逐篇许可。
- [中文阶段汇报 PPTX](slides/phase_report_zh.pptx)使用五张主图、全部 23 张分图与五张英文全名地图。可修改[汇报源文本](slides/phase_report_zh.md)或[生成脚本](scripts/slides.py)。
- 替换文稿引用的示例图后运行 `bash publication/build_documents.sh`，使用 Pandoc 重建 Word，并由 Python 的 python-pptx 重建 16:9 PowerPoint。替换图时同步更新摘要、统计值、方法设置和图注。结果稿当前对应 10 Mb，正式全范围结果仍待运行。

### 构图来源

采用先介绍队列与地域，再展示数据与结构，随后依次汇报关联、证据汇集和空间预测的顺序。世界／中国双地图参考项目本地地图构图和用户 Figures 与 figures1123 的双地图、结构与证据模板。地区和多方法图分别参考鸡的群体资源研究与多模型 GEA 论文。区域代表坐标的地图说明遵循本项目审核口径。[Figures 仓库](https://github.com/issacjohn9955-max/Figures) · [figures1123](https://github.com/issacjohn9955-max/figures1123) · [Genomics-Figure-Styles](https://github.com/1577377232/Genomics-Figure-Styles) · [Wang et al.](https://doi.org/10.1038/s41422-020-0349-y) · [Zhao et al.](https://doi.org/10.1186/s12711-025-00989-9) · [Forester et al.](https://doi.org/10.1111/mec.14584) · [Roberts et al.](https://doi.org/10.1111/ecog.02881) · [Natural Earth](https://www.naturalearthdata.com/about/terms-of-use/)
