# Chicken SV–environment workflow

**Current release.** For a new PC5/K10 multi-environment run, start with the [exploratory production guide](release_workflow/) and [engineering acceptance](docs/release_pc5_k10/). For the **full-genome individual-level partial RDA (66,082 SVs), `TEV29` climate-adaptation annotation, cross-regional parallel enrichment, and dual Pure-R / Python publication plotting suite (with bundled example data, sample PDFs, and AI Agent reuse guide)**, see [`tev_parallel_adaptation/`](tev_parallel_adaptation/) and [`docs/tev_parallel_adaptation/`](docs/tev_parallel_adaptation/). The earlier workflows below describe historical runs.


**[现行论文图 Fig. 1–5](figures_current/)** · [复现与目录说明](figures/) · [补充图与历史图](figures/supplement/) · [v2 数据、验收和缺项](docs/scientific_figure_v2.md)。Fig. 1–2 使用冻结 GEA 队列。Fig. 3–5 的关联、精细尺度和预测结果来自 1,505 只的 Chr1:1–10 Mb pilot。Fig. 3A 的正式全基因组 Circos 接口已提供，正式全基因组统计待定。

**当前正式面板：[1505只冻结面板](final_panel/README.md)，84个环境组、79,200条完整SV记录。后续分析使用 `final_panel/run.json`。旧 `pilot/` 为历史1484只试跑。**

**最终1505只的10 Mb试跑已完成：[结果与验收](final_panel_pilot/RESULTS.md) · [补充诊断图册](final_panel_pilot/figures/gallery.pdf)。**

**1505只入组名单已冻结；PC数、LFMM2 K及完整候选环境筛选仍需正式选择，试跑默认值不是已验证最优值。** [参数与环境选择审查](docs/parameter_review_20261202/参数与环境变量审查.txt) · [最终1505只全基因组PVE](docs/parameter_review_20261202/final1505_genome_PVE.pdf)

**完整方法说明：[最终1505只SV–环境关联工作流（中文）](docs/最终1505只_SV环境关联工作流说明_20261202.md)**，包含数据、环境、参数、统计方法、运行命令和待完成选择。

完整基因型以小块保存于 `final_panel/genotype_parts/`；首次运行时自动拼接，并用原始冻结SHA-256核验。也可执行 `python3 scripts/restore_panel_data.py final_panel` 手动还原。

[中文](#中文) · [English](#english) · [真实 10 Mb 试跑 / Observed pilot](pilot/README.md)

## 中文

本仓库从实测鸡 SV 分型和冻结的环境表出发，运行 **偏 RDA、LFMM2、偏秩相关及机器学习**。随附第 1 号染色体 `1:1–10,000,000` 的实测试跑输入、参数、校验和及完整运行输出，可以直接在另一台服务器复跑。公开试跑数据用替代样本 ID。

### 扩展算法、环境核验与论文制图

- [SV–环境扩展算法](extended/README.md)接入单环境 LFMM2、K 敏感性、偏秩与 RDA 阈值敏感性、同方向跨方法支持和空间随机森林。核心偏 RDA、联合 LFMM2、偏秩相关与核岭流程继续使用同一冻结输入。
- [环境—个体—基因型核对](audit/README.md)汇总冻结 1,505 只、QC 1,523 只登记及全范围／窗口两套验收。
- [科研图件与补充图复现](publication/README.md)提供现行 Fig. 1–5 的论文图、双语图注、补充图入口及[参考文献库](publication/references/README.md)。科研完成后统一制作论文稿和汇报。

### 审核与入组

| 状态 | 个体数 | 处理 |
| --- | ---: | --- |
| QC归档保留 | 1,523 | 全部已合并到同一联合VCF |
| 五项环境完整 | 1,518 | 93个区域代理点 |
| 环境未定位 / 小组不足3只 | 5 / 13 | 留在QC归档，不进入最终面板 |
| **最终后续分析面板** | **1,505** | **84个环境组，34个空间区块，79,200条记录** |
| 历史10 Mb试跑 | 1,484 | 旧参考结果，不代表当前最终面板 |

```bash
python3 tests/verify_final_panel.py final_panel/run.json
SV_PREPARE_ONLY=1 bash start_final.sh runs/final1505
bash start_final.sh runs/final1505
```

最终基因型与环境文件已随仓库交付并由SHA-256锁定；配置会拒绝被修改或混用的输入。逐只环境代理依据、单位、清洗和验证见[最终面板说明](final_panel/README.md)。

环境值来自 WorldClim 2.1 的 1970–2000 年 5 弧分数据。BIO3 是等温性，BIO15 是降水季节性，BIO18 是最暖季度降水量，wind 是全年 12 个月的常年风速均值，srad 是全年 12 个月的平均太阳辐射换算成 W/m²。区域代理点的气候与采样地证据分开解释。 [WorldClim 数据](https://www.worldclim.org/data/worldclim21.html)

### 分析设计

- **共同输入和 PCA。** VCF/BCF 按 ALT 拆列，保留部分或完全缺失的 GT。等位剂量按 `2 × ALT 拷贝数 / 成功判读倍性` 计算。群体频率使用成功判读的 ALT 拷贝数除以判读倍性。关联模型以实测 GT 为输入。PCA 的缺失项仅在中心化工作矩阵中投影到该位点观测均值。
- **PC3、PC5、PC10。** 三者分别代表同一套 PCA 的前 3、5、10 轴。偏 RDA、LFMM2 和偏相关用这三个规格进行敏感性分析。试跑 PCA 仅由同一 10 Mb 窗口计算。正式全基因组推断应预先确定结构校正方式并评估局部 PC 对结果的影响。
- **偏 RDA。** 按环境坐标组拟合完整、可变的等位频率，五个环境共同入模。以 SV PC、经纬度为条件项，输出整体、分环境边际与排序轴置换检验。试跑使用同一组 5° 区块内的 199 次置换。整体与轴通过门控后，载荷尾部用于候选筛查。 [vegan 置换说明](https://vegandevs.github.io/vegan/reference/anova.cca.html)
- **LFMM2。** 基于 LEA 拟合个体剂量与五个环境，试跑固定潜在维数 `K=5`。显式 PC 和经纬度另外入模。输出各环境的条件关联、名义与校准 P、BH q、有效分母及基因组控制系数。共享气候的个体仍需按环境组结构解读。 [LFMM2 原始论文](https://doi.org/10.1093/molbev/msz008)
- **偏秩相关。** 逐环境检验组等位频率，以 SV PC 和经纬度为协变量。各位点使用实际可估的组。每个环境和 PC 规格内单独做 BH 校正。
- **机器学习。** 用组等位频率预测区域代理气候，比较训练均值、地理、SV、地理+SV 四个核岭基线。外层留出地理区块，内层按训练区块选超参数。每一折只由训练组确定特征可用性、均值、方差、缩放和缺值投影。ML 不使用通过全样本计算的 PC 或关联显著位点。指标描述留出区块的预测表现。 [空间分块交叉验证](https://doi.org/10.1111/ecog.02881)

### 复跑

Linux 下需要 Python 3.10+、`requirements.txt` 所列包、bcftools，以及安装 LEA、vegan、permute、jsonlite 的 R。LEA 可用 Bioconductor 安装。用 `SV_R_LIBRARY` 指定额外 R 库。

```bash
python3 -m pip install -r requirements.txt
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python3 scripts/workflow.py example/run.json runs/synthetic
bash start.sh pilot/run.json runs/chr1_10mb
bash status.sh runs/chr1_10mb
```

`start.sh` 用 setsid 和 nohup 启动后台任务，使用 tmux 展示状态。每次最长 6 小时，失败最多尝试 3 次，间隔 60 秒。各阶段记录输入、软件及 SHA-256，已验收的阶段可复用。修改输入、软件、配置或源码时用新输出目录。

运行结束后，使用下面的命令对照入组、模型和机器学习的参考输出。

```bash
python3 tests/verify_pilot.py runs/chr1_10mb
```

### 论文图和诊断图

[主图复现](figures/README.md)和[当前成品](figures_current/)共用规范路径。试跑诊断、历史 1,484 只图册和模拟扩展图型见[补充图索引](figures/supplement/)。

```bash
python3 figures/render_main.py --figures 1 3 --out runs/current_plots
python3 figures/render.py --run pilot/results --audit pilot/environment_audit --out runs/chr1_diagnostics
```

`SV_RENDER_FIGURES=main` 在验证完成的正式统计运行后重绘 Fig. 1–2，或在与归档 Chr1 pilot 一致的试跑完成后重绘 Fig. 1–5 的论文版。Fig. 2 和 4B 需要设置 `SV_WORLDCLIM_RASTERS`。原 `SV_RENDER_FIGURES=1` 继续绘制本次运行的补充与诊断图。

### 全面板核对与本地输入准备

[全面板预检与组装](preflight/README.md)保留历史31个后补call的预检和79,195条严格共有记录组装。当前最终面板已使用完成等位映射的统一联合VCF，交付全部79,200条记录，详见[最终面板](final_panel/README.md)。

### 正式运行前检查

先用同一份配置和输出目录跑准备阶段。查看位点可用性及环境共线性后，使用同一命令去掉 `SV_PREPARE_ONLY=1`，即可复用已验收的准备结果并继续建模。

```bash
SV_PREPARE_ONLY=1 bash start.sh runs/panel_inputs/run.json runs/panel_analysis
bash status.sh runs/panel_analysis
```

- `prepared/environment_design.tsv` 和 `prepared/environment_vif.tsv` 列出组、个体两种单位在 PC 3/5/10 下的设计秩、残差自由度及各预测项 VIF。`environment_correlations.tsv` 给出按环境组等权计算的 Pearson 相关。VIF 大于 5 标记供复核，变量取舍仍由研究设计决定。
- `prepared/marker_catalog.tsv.gz` 记录每个 ALT 的可判读个体数、可估频率的环境组数，以及 LFMM2 和 RDA 的入模资格。观察到的缺失 GT 继续保留为缺失。
- 正式模板启用区块内 RDA 置换和 LFMM2 Gram 求解器，公开 10 Mb 配置保留原 LEA 求解设置。两种 LFMM2 求解器使用同一目标函数、潜在因子维数、效应检验及校准。Gram 版从样本间乘积矩阵求潜在因子，三个 PC 规格共用该矩阵。 [操作与底层原理](docs/full_panel_run.md)

### 文件索引

| 路径 | 用途 |
| --- | --- |
| [final_panel_pilot/](final_panel_pilot/) | 最终1505只的10 Mb输入、12阶段结果、17张图及历史对照 |
| [final_panel/](final_panel/) | 当前唯一正式1505只全基因组GT输入、环境、配置、来源证据及冻结清单 |
| [pilot/](pilot/) | 10 Mb 替代 ID 的 GT-only BCF 和索引、两张冻结模型输入表、1,488 个体的环境对照、审核及参考输出 |
| [pilot/results/](pilot/results/) | 首次实测的全部 12 阶段结果，包含全位点关联、排序载荷和 ML 留出预测 |
| [pilot/environment_audit/](pilot/environment_audit/) | 1,534 个保留个体的分型与环境对照、83 个代理点、50 个暂挂、223 个上游排除及证据核对 |
| [figures/](figures/) · [figures_current/](figures_current/) | 现行 Fig. 1–5、共享库和补充图 |
| [preflight/](preflight/) | 31 个后补 call 的全面板核对、严格共有位点和本地 BCF 组装 |
| [scripts/](scripts/) | `freeze_curated_window.py` 生成试跑输入，`prepare.py` 计算 PCA 和方法矩阵，`models.R` 运行偏 RDA/LFMM2，`partial_correlation.py` 运行偏相关，`ml_predict.py` 运行机器学习，`workflow.py` 调度和验收 |
| [configs/run.template.json](configs/run.template.json) | 正式配置。路径相对于 JSON 所在目录。使用已对齐的联合 BCF/VCF、每个体一行的样本 TSV 和每环境组一行的气候 TSV |
| [example/](example/) | 可快速验证程序和依赖的模拟示例 |
| [tests/](tests/) | 试跑结果对照、LFMM2 求解器一致性、气候重提及原始窗 GT 对照 |
| [docs/](docs/) | [LFMM2 和 RDA 操作与原理 PDF](docs/SV_PC_LFMM2_RDA_操作与原理.pdf) |

正式分析输入细节、试跑窗口和结果口径见 [pilot/README.md](pilot/README.md)。仓库使用条款见 [LICENSE](LICENSE)。


## English

This repository runs partial RDA, LFMM2, partial rank correlation and kernel ridge prediction on observed chicken SV calls. The bundled chromosome 1 pilot covers VCF positions **1–10,000,000 inclusive**. It includes an indexed, GT-only BCF with pseudonymous sample IDs, aligned environment inputs, provenance checks and reference results for rerunning the analysis on another server.

The **final analysis panel** is frozen at **1,505 animals, 84 environmental groups, 34 spatial blocks and 79,200 graph records**. The complete pseudonymous GT-only BCF, environment inputs, provenance and SHA-256 contract are in [final_panel/](final_panel/README.md). Run `python3 tests/verify_final_panel.py final_panel/run.json` and `bash start_final.sh runs/final1505`. The configuration rejects modified or substituted frozen inputs. Of 1,523 QC-retained animals, five with unresolved environments and thirteen in groups smaller than three remain outside the final panel. The historical 1,484-animal regional pilot and 79,195-record preflight remain archived references; their outputs are not final-panel results.

Three association methods each run with the first 3, 5 or 10 of the same SV PCs. RDA and partial rank correlation operate on group allele frequencies. LFMM2 uses complete observed individual dosage columns, jointly models the environmental predictors and fixes the latent dimension at K=5. The pilot PCs come from the 10 Mb window. The prediction workflow uses leave-one-spatial-block-out evaluation with grouped inner tuning and training-only feature preprocessing. The reference run is a regional reproducibility check.

Run `bash start.sh pilot/run.json runs/chr1_10mb`, monitor with `bash status.sh runs/chr1_10mb`, and compare with `python3 tests/verify_pilot.py runs/chr1_10mb`. The [complete results](pilot/results/) and [environment audit](pilot/environment_audit/) include the full model outputs and sample-level curation decisions. The dependencies, entry points and additional files are listed above. See the [pilot guide](pilot/README.md) for the exact cohort and file-level contract.

The [current figure gallery](figures_current/) links to the canonical paper and presentation exports. Figures 1–2 show the frozen cohort and environment. Figures 3B–G and 4A–G use the final-panel Chr1:1–10 Mb pilot. Fig. 3A and the genome-wide Fig. 3–4 remain pending. The [figure workflow](figures/) and [supplement](figures/supplement/) document reproduction and archived diagnostics.

The [full-panel preflight](preflight/README.md) documents the 31 supplementary calls and the strict 79,195-record local assembly.

Use `SV_PREPARE_ONLY=1 bash start.sh CONFIG OUTPUT` to check the model inputs and write per-allele callability, climate correlations and PC-specific VIF reports. Running the same command without the flag resumes from the verified preparation checkpoint. The formal template uses blocked RDA and a shared sample Gram matrix for the LFMM2 latent fit. The published regional pilot retains the LEA solver. See the [full-panel run guide](docs/full_panel_run.md) for interpretation and solver verification.

## 2026-12-02 SV 自填充与参数复核

[选择性自填充面板](final_panel_imputed_v1/) · [PC5 工作规格及 LFMM2 校准报告](docs/parameter_freeze/) · [论文与投影版诊断图](figures/supplement/parameter_selection/)

## 2026-12-03 空间推断与逐位点缺失诊断

[完整 ALT 空间推断对照](docs/spatial_inference/) · [逐位点缺失感知资格及独立验证](docs/locus_inference/)

## Workflow development v2

The [scientific validation](docs/workflow_development_v2/), [portable preflight](deployment/) and [stage manuscript and slides](publication/deliverables/workflow_development_v2/) summarize work on genotype calling, locus-wise inference and spatial calibration. Production GEA is pending. See the [decision record](deployment/acceptance.json) for the open statistical gates.

## Multi-environment discovery and validation

The [35-factor WorldClim release](docs/multi_environment/) retains the frozen cohort and adds per-environment marginal inference, shared PC/K diagnostics and scoped discovery evidence. See the [multi-environment batch and deployment guide](multi_environment/) for validated restart, policy and output contracts.

## Frozen PC5/K10 exploratory production release

For new work use [the release workflow](release_workflow/) and [frozen master configuration](release_workflow/config.json). The release supports separately authorized exploratory production on a destination server and preserves statistical risk labels. Older K5/K20 settings belong to archived analyses. The [Chinese validation report](docs/release_pc5_k10/) records the engineering tests and remaining scientific limitations.

## 2026-12 Individual-Level Partial RDA, TEV29 & Cross-Continental Parallel Adaptation (`tev_parallel_adaptation/`)

- **Reusable Analysis & Dual-Stack Plotting Workflow (Pure-R + Python)**: [tev_parallel_adaptation/](tev_parallel_adaptation/) · [AI Agent Reuse Guide](tev_parallel_adaptation/AGENT_REUSE_GUIDE.md)
  - Full-genome individual-level Partial RDA (`N = 1,505 × 66,082 SVs`, `Condition(PC1–PC5)`, 7 non-collinear `VIF < 5` climate drivers, 3-level permutation tests, Yuan et al. 2026 outlier calling & Fisher enrichment).
  - Cross-regional parallel climate convergence classifier (`A1/A2/B/C/D`), `TEV29` annotation/QC tiering, and **Module 1 (7 trans-continental parallel TEVs)** publication-grade **Pure-R (`ggplot2 + sf + scatterpie`, 100% English SCI figures)** & **Python** plotting pipelines with bundled pseudonymous `example_data/` ready to rerun out of the box.
- **Bundled Sample PDFs, Markdown & Excel Reports**: [docs/tev_parallel_adaptation/](docs/tev_parallel_adaptation/)
  - [Module 1 Chinese Analysis + Pure-R English SCI Figure Atlas (PDF)](docs/tev_parallel_adaptation/Module1_跨洲平行适应7位点_中文专业解析与R英文图集_20261210.pdf)
  - [TEV29 Detailed Technical Report (Markdown)](docs/tev_parallel_adaptation/TEV29_气候适应转座子结构变异详细专业解析报告_20261209.md) · [(PDF)](docs/tev_parallel_adaptation/TEV29_气候适应转座子结构变异详细专业解析报告_20261209.pdf) · [(Excel)](docs/tev_parallel_adaptation/TEV29_气候适应转座子结构变异明细表_20261209.xlsx)
  - [Cross-Regional Parallel Enrichment & Climate Convergence Report (PDF)](docs/tev_parallel_adaptation/TEV29_跨区域平行富集与气候趋同专题分析报告_20261209.pdf)
