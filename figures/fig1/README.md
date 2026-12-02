# Figure 1 独立图件

按论文从队列地理分布到样本组成的顺序展示。每张图独立存放，包含 600 dpi PNG、PDF、SVG。两套图件共用 [R 源码](scripts/)。整个 Figure 1 包含地图、两种选育群体数量图和两种地方鸡及其他鸡群数量图。每个队列都有论文和 PPT 两种样式。

| 图件 | 冻结 GEA 论文版 | 冻结 GEA PPT 版 | QC 论文版 | QC PPT 版 |
| --- | --- | --- | --- | --- |
| 1A 全球及亚洲局部图 | [文件夹](output/gea/paper/Fig1A/) | [文件夹](output/gea/ppt/Fig1A/) | [文件夹](output/qc/paper/Fig1A/) | [文件夹](output/qc/ppt/Fig1A/) |
| 1B 横向柱形图 | [文件夹](output/gea/paper/Fig1B_bar/) | [文件夹](output/gea/ppt/Fig1B_bar/) | [文件夹](output/qc/paper/Fig1B_bar/) | [文件夹](output/qc/ppt/Fig1B_bar/) |
| 1B 棒棒糖图 | [文件夹](output/gea/paper/Fig1B_lollipop/) | [文件夹](output/gea/ppt/Fig1B_lollipop/) | [文件夹](output/qc/paper/Fig1B_lollipop/) | [文件夹](output/qc/ppt/Fig1B_lollipop/) |
| 1C 横向地区分类图 | [文件夹](output/gea/paper/Fig1C_bar/) | [文件夹](output/gea/ppt/Fig1C_bar/) | [文件夹](output/qc/paper/Fig1C_bar/) | [文件夹](output/qc/ppt/Fig1C_bar/) |
| 1C 双层环形图 | [文件夹](output/gea/paper/Fig1C_sunburst/) | [文件夹](output/gea/ppt/Fig1C_sunburst/) | [文件夹](output/qc/paper/Fig1C_sunburst/) | [文件夹](output/qc/ppt/Fig1C_sunburst/) |

## 数据与验收

- GEA 联结冻结的样本、环境、来源与组表，核对 manifest 哈希、成员关系、每组数量及坐标。1,505 只样本、84 个环境代表点，与分析面板的 79,200 条 SV 图记录对应。90 个原始标签归并为 86 个。
- QC 使用公开的逐只分型和环境审核表。1,523 只样本中，1,518 只具有可用坐标，在 93 个代表点展示。5 只坐标未核实，仍计入数量图。94 个原始标签归并为 90 个。79,200 条记录是冻结 GEA 面板的元数据。
- 品种归并使用审核仓库对照表和已有英文标签。跨亚种或批次的原鸡记录保留来源标签。地理区域按品种来源和登记身份复核。丝羽乌骨鸡 21 只归入中国地方鸡，区域暂记未核实。西藏及藏鸡群组包含四川甘孜藏鸡。环境代理点只决定地图点位。
- 图 1A 使用历史 Natural Earth 晕渲 JPEG 和地图底图。按同一经纬网格裁切、绘制，符号面积与个体数量成正比。亚洲密集区优先标注个体数较多且位置不同的品种点。其余位置可查点位表。两套数据均没有同点混合群体类别，脚本保留按比例画饼的分支。SVG 中点位、引导线和边界为矢量，地形为嵌入栅格。地图边界沿用历史仓库素材，正式发表所需的审图状态有待确认。
- 图 1C 计入中国地方鸡、原鸡及近缘类群和日本大军鸡。环形图的每个外层扇区表示一个品种，短弧省略圈外编号以避免遮挡。完整的扇区顺序、角度和数量见同目录 `breed_index.tsv`。

| 数据 | GEA | QC |
| --- | --- | --- |
| 逐只分类与审核字段 | [TSV](output/gea/data/individual_classification.tsv) | [TSV](output/qc/data/individual_classification.tsv) |
| 品种地区对照和数量 | [TSV](output/gea/data/classification_audit.tsv) | [TSV](output/qc/data/classification_audit.tsv) |
| 地图点位与品种数量 | [TSV](output/gea/data/map_label_counts.tsv) | [TSV](output/qc/data/map_label_counts.tsv) |
| 验收信息 | [JSON](output/gea/validation/validation.json) | [JSON](output/qc/validation/validation.json) |

## 复现

从仓库根目录运行以下命令。需要带 Cairo 的 R、`jsonlite`、`sha256sum`，以及装有 Pillow 的 Python。通过 `FIG1_PYTHON` 指定 Python 路径。可以在输出路径后追加 `gea` 或 `qc` 仅生成一个队列。

```bash
Rscript figures/fig1/scripts/render_fig1.R runs/fig1
(cd figures/fig1 && sha256sum -c validation/SHA256SUMS)
```

视觉参考为历史世界地形图与中国详情图，以及 Yuan 等在地区群体制图中的信息层级。分类可编辑表和原名称对照表位于 `data/`。[历史地图一](https://github.com/issacjohn9955-max/Figures/blob/main/world_distribution_map/fig_china_real_world_china.png) · [历史地图二](https://github.com/issacjohn9955-max/Figures/blob/main/world_distribution_map/fig_world_distribution_relief.png) · [Yuan 等论文](https://doi.org/10.24272/j.issn.2095-8137.2025.592) · [样本审核](https://github.com/issacjohn9955-max/SV-environment-audit)
