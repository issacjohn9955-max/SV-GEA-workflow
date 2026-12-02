# Figure 1 独立图件

按论文从队列地理分布到样本组成的顺序展示。每张图独立存放，包含 600 dpi PNG、PDF、SVG。两套图件共用 [R 源码](scripts/)。整个 Figure 1 包含地图、两种选育群体数量图和两种地方鸡及其他鸡群数量图。既有 PPT 版式存于历史输出，当前发布以论文图为准。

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

## v2 · Proxy maps and genomic structure

- [独立全球和中国代理地图、PCA 与解释率图](../../figures_current/fig1/)。区域地图按组内样本数选取最多八个标注，引线连接到环境代理点。标签为该代理点登记中人数最多的展示名称，完整清单仍使用基线输出。地图采用经纬度等距显示，投影面积不用于定量比较。点面积与组样本数成比例。
- [全基因组 PC1–PC10](data/genome_pca/final1505_genome_PC1_PC10.tsv)来自[参数审查](../../docs/parameter_review_20261202/WHOLE_GENOME_PCA_SUMMARY.json)，通过冻结 BCF 独立重算并校验。[PCA 验证](validation/v2_pca.json)列出得分和特征值一致性与输入散列。
- 全基因组 79,200 条图记录展开为 79,173 个 ALT 列。参与 PCA 的 78,427 列满足至少两个成功分型且剂量方差非零。每个 ALT 按实际二倍体或单倍体 GT 的 ALT 拷贝数计算剂量，按可用剂量均值和总体标准差进行标准化。缺失值在标准化空间填 0。使用标准化样本 Gram 矩阵的精确特征分解。未应用 LD 剪枝或 MAF 阈值。
- 同一坐标轴分别显示全队列 PC1–PC2、PC1–PC3、PC2–PC3，及突出显示中国地方鸡的全队列投影。补充的[子群 PCA](../fig3/data/v2/loco_chinese_indigenous_scores.tsv)在 1,326 只地方鸡中用 63,618 个变异 ALT 单独拟合，并排除整个 Chr1。两个 PCA 的得分尺度与轴方向由各自拟合定义。
- 前 3、5、10 个全基因组 PC 分别解释 5.97%、7.78%、10.54%。这些标注用于比较结构校正配置。参数选择结合 Fig. 3 的结构敏感性与模型目的。
- 地图边界来源及正式审图状态见[共享素材记录](../shared/assets/)。所有点表示用于提取气候值的区域代理坐标。B/C 两种替代版式及旭日图完整品种索引继续纳入交付。

```bash
python figures/fig1/scripts/plot_structure.py --out runs/fig1-v2
```

**中文图注。** A，世界与中国附近的气候代表点，点面积表示环境组样本量，标注来自审核后的登记名称。B，选育群体品种组成。C，地方鸡与其他群体的地区和品种构成，完整清单见随图索引。D，全基因组 SV PCA 及中国地方鸡投影，独立子群图使用排除 Chr1 后单独拟合的轴。E，前 50 个 PC 的单轴与累计解释率，标出候选校正配置。

**English caption.** A, World and China-region climate proxies with circle area proportional to group sample size and labels from the reviewed registry. B, Composition of selected breeds. C, Region and breed composition of indigenous and other populations, with the complete breed index retained. D, Genome-wide SV score planes and the projection of Chinese indigenous chickens, with a separate subgroup fit from markers outside Chr1. E, Component and cumulative proportions of variance explained for the first 50 PCs, with markers at candidate adjustment dimensions.
