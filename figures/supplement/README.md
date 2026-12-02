# 通用诊断与补充绘图

绘图读取已经完成的统计输出。默认选 PC3 来显示单个模型，另出 PC3、PC5、PC10 的共同敏感性和候选重叠图。支持切换 PC、环境因子和指定 SV。输出为英文 PNG、单页 PDF、合订图册、清单和 SHA-256 校验和。

## 从实际试跑结果直接出图

仓库附带 [1 号染色体前 10 Mb 的完整图册](../../pilot/figures/gallery.pdf)和单图。它使用 1,484 个体、81 个环境组的已发布结果。地图位置表示环境代理点，图中的显著性和预测性能对应同一次 10 Mb 试跑。

```bash
python3 -m pip install -r requirements.txt
python3 figures/render.py \
  --run pilot/results --audit pilot/environment_audit \
  --pc 3 --label 'Chromosome 1 · 1–10 Mb pilot' \
  --out runs/chr1_plots
(cd runs/chr1_plots && sha256sum -c SHA256SUMS)
```

`--environment` 控制单变量图。默认使用运行配置中的首个环境变量，焦点图默认选择最靠前的已检验位点。若希望焦点图使用同一个环境，显式传入 `--environment`。用 `--locus SV…` 指定焦点位点时，应使用同一次运行的 `marker_catalog.tsv.gz` 中的 ID。焦点图是描述性诊断，记录频率与校正秩残差。Manhattan 图以实测基因组坐标为横轴，模拟剂量表使用标记索引。

### 启动完整分析并自动出图

```bash
SV_RENDER_FIGURES=1 SV_FIGURE_AUDIT=pilot/environment_audit \
  SV_FIGURE_LABEL='Chromosome 1 · 1–10 Mb pilot' \
  bash start.sh pilot/run.json runs/chr1_with_figures
bash status.sh runs/chr1_with_figures
```

`SV_FIGURE_PC`、`SV_FIGURE_ENVIRONMENT`、`SV_FIGURE_LABEL` 和 `SV_FIGURE_EXTENSIONS` 可按需指定。正式运行的审核样本表须与入模个体对齐。统计步骤完成后后台任务生成 `OUTPUT/figures/`，其中 `gallery.pdf` 可直接浏览，`manifest.tsv` 可查每张图的产出状态。相同输入、代码和版本可复用经校验的图件。更改输入时使用新输出目录。

### 诊断图索引

| 文件前缀 | 主要内容 |
| --- | --- |
| `01–03` | 队列人数与组大小、全球及亚洲环境代理点、五变量覆盖及相关性 |
| `04–05` | SV PCA 和碎石图、基因型可用性与方法的位点范围 |
| `06–09` | 偏秩相关和 LFMM2 扫描、LFMM2 QQ 与基因组校准、PC3/5/10 敏感性 |
| `10–11` | 偏 RDA 排序、环境箭头、约束轴、载荷及边际检验 |
| `12–14` | 方法间检验覆盖和匹配统计、焦点 SV、区域变异目录 |
| `15–17` | 空间留出预测与配对误差、同一环境的匹配统计边际分布、PC 配置间 Jaccard 重叠 |

RDA 图使用实际执行的整体、边际和轴置换输出。LFMM2 扫描显示基因组控制 P 值，q 阈值以图旁发现数和圈点表达。候选单位在图中标明。ML 配对误差以各环境的标准差表示，便于在同一图中比较不同单位的变量。

## 补充图型和输入表

已有数据即可填入各 TSV。基于同一分析口径准备输入并记录来源。输入目录必须包含 `dataset.json`，例如 `{"kind":"observed","label":"Primary cohort, version 1"}`。任何缺文件的图型会在 `manifest.tsv` 标为 `missing_inputs`。以下表头示例及已生成的模拟输入在 [example_inputs/](example_inputs/)，可预览 [补充图型样图册](extension_gallery.pdf)。

```bash
python3 figures/render.py --extensions figures/supplement/example_inputs --out runs/figure_examples
python3 figures/supplement/make_demo.py runs/new_example_inputs
```

| 图型 | 文件及主要列 |
| --- | --- |
| E01 采样地与地区人数 | `sampling_sites.tsv` · `lon lat region n` |
| E02 匹配 SNP 和 SV PCA、气候区 | `matched_pca.tsv` · `sample zone sv_pc1 sv_pc2 snp_pc1 snp_pc2`，两类 PC 来自同一批个体 |
| E03 树与祖源 | `tree_edges.tsv` · `x0 y0 x1 y1`。 `ancestry.tsv` · `sample order K1 K2 …`，order 对应树的叶端 y 坐标 |
| E04 区域关联、注释与 LD | `regional_association.tsv` · `locus position model p estimate`。 `regional_features.tsv` · `start end strand label`。 `regional_ld.tsv` · `left right r2` |
| E05 单环境、联合模型或 K 敏感性 | `fit_comparison.tsv` · `model environment estimate se`，可附 `discoveries tested` |
| E06 独立队列和留出效应 | `external_validation.tsv` · `cohort estimate low high n` |
| E07 队列情景和候选交集 | `scenario_evidence.tsv` · `scenario locus environment q` |
| E08 TE 家族及富集 | `te_enrichment.tsv` · `family n_candidate n_eligible odds_ratio q` |
| E09 全基因组环形轨道 | `genome_tracks.tsv` · `chrom start end track value`，每条染色体末端区间应达到所用参考组装长度 |
| E10 生态位与随机零分布 | `niche_points.tsv` · `cohort axis1 axis2`。 `niche_null.tsv` · `kind statistic`，一行为 `observed` |
| E11 隔离距离与环境距离 | `isolation.tsv` · `marker_set geo_km environment_distance genetic_distance` |
| E12 环境变量贡献 | `variable_importance.tsv` · `model environment importance`，仅对照同一尺度的指标 |
| E13 TE 与局部 SV 结构 | `architecture.tsv` · `track start end label` |
| E14 泛基因组频谱 | `pangenome.tsv` · `variant_class frequency` |

区域输入须使用同一基因组组装及等位方向。TE 家族图依赖经验证的注释及富集背景。树、LD、零分布、验证与贡献图展示外部提供的分析结果。图型与之前 27 张项目图、19 个参考构图和 27 个样式样例的对应关系见 [历史索引](legacy_index.tsv)。地图使用 [Natural Earth 公共领域底图](https://www.naturalearthdata.com/about/terms-of-use/)。

## English

`render.py` reads completed SV-GEA outputs and optional extension tables. It produces individual PDF figures, PNG previews, a multi-page gallery, and checked provenance. The observed pilot gallery uses the published chromosome 1 window and replacement sample IDs. Choose `--pc`, `--environment` or `--locus` to focus a plot. Extension datasets carry an explicit observed or synthetic label. Use `SV_RENDER_FIGURES=1` to render after the statistical workflow.

## 随附的补充图与冻结图册

| 口径 | 可直接查看 |
| --- | --- |
| 1,523 只分型 QC，1,518 只有代理坐标 | [Fig. 1 的 QC 变体](../fig1/output/qc/) · [QC 入组流图](publication/panels/01_cohort/) · [登记品种目录](publication/panels/05_breed_roster/) · [英文全名地图集](publication/atlas/) |
| 1,505 只冻结面板 Chr1:1–10 Mb 原发布图册 | [17 张归档诊断](../../final_panel_pilot/figures/) · [SV PCA 与碎石图](../../final_panel_pilot/figures/04_sv_pca.pdf) · [可判读率](../../final_panel_pilot/figures/05_callability.pdf) · [空间预测](../../final_panel_pilot/figures/15_ml_spatial_cv.pdf) |
| 1,505 只全基因组 PCA 设计诊断 | [PVE 碎石曲线](../../docs/parameter_review_20261202/final1505_genome_PVE.pdf) · [特征值与解释率](../../docs/parameter_review_20261202/final1505_genome_pca_all_eigenvalues.tsv) |
| 同一 1,505 只 pilot 与扩展模型 | [23 张 R 独立图](publication/panels/) · [RDA 整体置换](publication/panels/17_rda_tests/) · [轴检验](publication/panels/18_rda_load/) · [空间区块](publication/panels/22_blocks/) · [随机森林](publication/panels/23_forest/) · [已发布扩展数据](publication/extension/) |
| 1,484 只历史 Chr1:1–10 Mb 试跑 | [17 张历史图册](../../pilot/figures/gallery.pdf) |
| 模拟输入 | [14 个扩展构图示例](extension_gallery.pdf) |

[现行主图](../../figures_current/) · [逐图替代关系](../../docs/figure_integration/replacement.tsv) · [补充论文和汇报的复建入口](../../publication/)
