# Fig. 4 · Fine-scale characterization of environment-associated structural variants

本图使用冻结面板的 **Chr1 前 10 Mb pilot**。冻结面板含 1,505 只鸡、84 个环境组、34 个空间区块和 79,200 条图变异记录。Pilot BCF 有 1,452 条记录，统计目录含 1,451 个 ALT 列，其中 848 个具备完整变异剂量并进入 LFMM2。工作区已完成的历史全基因组分析对应 1,484 只鸡。冻结 1,505 只的全基因组产物尚未具备完整验证记录。

## 图件索引 · Figure index

| 面板 | 主候选预览 | 其余候选、数据与双语图注 |
| --- | --- | --- |
| A · 区域关联与基因结构 | [PNG](fig4A_regional_association/output/pilot/SV000001443_A1__BIO18/regional.png) | [A 目录](fig4A_regional_association/) |
| B · ALT 频率地理分布 | [晕渲](fig4B_geographic_frequency/output/pilot/SV000001443_A1__BIO18/relief.png) · [气候](fig4B_geographic_frequency/output/pilot/SV000001443_A1__BIO18/worldclim.png) | [B 目录](fig4B_geographic_frequency/) |
| C · 原始环境梯度与偏秩 | [C1](fig4C_environmental_gradient/output/pilot/SV000001443_A1__BIO18/raw_gradient.png) · [C2](fig4C_environmental_gradient/output/pilot/SV000001443_A1__BIO18/partial_rank.png) | [C 目录](fig4C_environmental_gradient/) |
| D · 等位基因、分型及品种频率 | [D1](fig4D_population_frequency/output/pilot/SV000001443_A1__BIO18/group_alleles.png) · [D2](fig4D_population_frequency/output/pilot/SV000001443_A1__BIO18/group_genotypes.png) · [D3](fig4D_population_frequency/output/pilot/SV000001443_A1__BIO18/breed_frequency.png) | [D 目录](fig4D_population_frequency/) |
| E · PC、latent K 与单环境敏感性 | [E1](fig4E_robustness/output/pilot/SV000001443_A1__BIO18/lfmm_robustness.png) · [E2](fig4E_robustness/output/pilot/SV000001443_A1__BIO18/extended_sensitivity.png) | [E 目录](fig4E_robustness/) |
| F · 局部 LD | [全队列](fig4F_local_LD/output/pilot/SV000001443_A1__BIO18/ld_all.png) · [中国地方鸡](fig4F_local_LD/output/pilot/SV000001443_A1__BIO18/ld_chinese_indigenous.png) | [F 目录](fig4F_local_LD/) |
| G · 断点与功能注释 | [断点](fig4G_SV_architecture/output/pilot/SV000001443_A1__BIO18/architecture.png) · [调控邻域](fig4G_SV_architecture/output/pilot/SV000001443_A1__BIO18/regulatory_context.png) | [G 目录](fig4G_SV_architecture/) |

每个面板的 `output/pilot/<locus>__<ENV>/` 包含 600 dpi PNG、单页 PDF、带可编辑文字的 SVG 。旧版 `_ppt.png` 作为归档保留。SVG 地图底图为内嵌栅格。

## 候选与解释

| ALT 列 | 环境 | VCF POS | REF 相对 ALT 的缺失区间（1-based inclusive） |
| --- | --- | ---: | --- |
| SV000001443_A1 | BIO18 | 9,855,088 | 9,855,089–9,855,442（354 bp） |
| SV000000026_A1 | BIO3、BIO15 | 87,806 | 87,807–121,749（33,943 bp） |
| SV000001444_A1 | BIO15、BIO18 | 9,862,155 | 9,862,156–9,862,683（528 bp） |

五个组合是该 pilot 的 LFMM2 PC3、PC5、PC10 在 BH q ≤ 0.05 下的交集。主候选按任务预指定，其余按 locus/environment 排列。模型共享冻结队列，交集用于评价 PC 敏感性。正式偏秩检验中，五个组合的 q 均高于 0.05。阻断置换的 RDA 全局 P 分别为 0.160、0.085、0.105，整体门控均未通过。功能证据包括同组装的参考序列、RefSeq、RepeatMasker 和 Ensembl 调控注释。关联结果不支持确定适应性或因果性。

- [候选清单与原始统计量](data/candidate_registry.tsv)
- [RDA 全局检验](data/rda_global.tsv) · [RDA 轴门控](data/rda_axes.tsv)
- [扩展 LFMM2 输出摘录](data/extended_lfmm.tsv) · [扩展检查点](data/extended_sources.tsv)

## 数据、坐标与复现

- 使用仓库冻结的 pilot BCF/CSI、组及个体设计、ALT 目录、组频率、LFMM 剂量与三套模型的结果及校准诊断。所有 BCF 计数采用 `scripts/prepare.py` 的 GT 与倍性规则。D3 使用 Fig. 1 审核品种映射。图件目录仅保存聚合派生数据。
- GRCg7b Chr1 的 BCF contig 长度为 196,449,156 bp。项目 Chr1 FASTA 与 RefSeq `NC_052532.1` 的整条染色体序列完全相同。三个候选的 VCF REF 均与 RefSeq 切片逐碱基一致。基因使用 RefSeq Release 106 GFF3。重复区间来自历史 Circos 的 LINE、LTR、SINE、DNA RepeatMasker copies BED。转换为 1-based inclusive 后直接使用。分段编号的本地 EDTA 输出缺少可靠的坐标映射，已排除。参见[注释来源](data/annotations/sources.tsv)和[比对记录](data/annotations/reference_checks.tsv)。[RefSeq GRCg7b](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_016699485.2/) · [历史 Circos](https://github.com/issacjohn9955-max/Figures/tree/main/fig1_chicken_GRCg7b_circos)
- 参考 Yuan 等 Fig. 5–8 的局部信号、地理频率、基因邻域与功能证据配置。参考两个历史地图版式，并继承 Fig. 1 的群体颜色及 Fig. 2 的环境颜色。B 使用 Fig. 1 已有的 Natural Earth 1:50m 晕渲及 WorldClim 2.1 的 5 arc-min BIO3、BIO15 和 BIO18。中国细图复用 Fig. 1 省界和海域素材，正式发表所需审图状态仍待核实。[Yuan 等 2026](https://doi.org/10.24272/j.issn.2095-8137.2025.592) · [WorldClim 2.1](https://www.worldclim.org/data/worldclim21.html) · [历史世界与中国详图](https://github.com/issacjohn9955-max/Figures/tree/main/world_distribution_map)
- G2 使用 Ensembl Regulation 2026-08 的 GRCg7b GFF3。源文件按响应字节数与 gzip 完整性核对，直接按 Chr1 坐标取局部，无需 LiftOver。调控标签汇总多个开放染色质及组蛋白实验，组织特异性 ATAC/ChIP 信号和 ChickenGTEx 表达仍待位点级匹配。缺失发生方向及其分子影响需要其它证据。扩展工作流现有留一环境组结果为空。[Ensembl 轨道与组装](https://regulation.ensembl.org/trackhub/docs/trackhub.html) · [数据使用范围](https://www.ensembl.org/about/articles/ensembl-content-disclaimer) · [源文件校验](data/annotations/ensembl_regulation_source.tsv)

从仓库根目录执行。默认读取本仓库的冻结输入。可通过 `FIG4_SOURCE_ROOT` 指定采用当前目录结构和同一冻结版本的其他检出目录。需要 Python ≥ 3.11、numpy、pandas、scipy、matplotlib、Pillow、bcftools。输出验收另需 Poppler 的 `pdfinfo`。本次使用 workspace 的 Miniconda Python。

```bash
fig4=figures/fig4
bash "$fig4/scripts/render_background" --rasters /path/to/worldclim-5m-tiffs --out runs/fig4
bash "$fig4/scripts/render_status"
python "$fig4/fig4G_SV_architecture/scripts/plot.py" --locus SV000001443_A1 --environment BIO18 --out runs/fig4-single
python "$fig4/scripts/utils/validate.py" --out runs/fig4
```

单独重绘任一面板时运行其 `scripts/plot.py`。只有 B 使用 `--rasters`，目录需要 `wc2.1_5m_bio_{3,15,18}.tif`。也可用 `SV_WORLDCLIM_RASTERS` 指定栅格目录。 预览使用 `--profile preview --out runs/fig4-preview`，在独立目录中保存 135 dpi PNG 和派生表。较长的整批渲染可由 `scripts/render_background` 启动，通过 `scripts/render_status` 或 tmux 的 `fig4-progress` 查询。后台日志使用 Asia/Shanghai 时间。

```bash
python "$fig4/scripts/utils/annotations.py" \
  --refseq-fasta /path/to/GCF_016699485.2_bGalGal1.mat.broiler.GRCg7b_genomic.fna \
  --project-fasta /path/to/7b_genome.fa \
  --genes /path/to/GCF_016699485.2_bGalGal1.mat.broiler.GRCg7b_genomic.gff \
  --repeat-beds /path/to/fig1_chicken_GRCg7b_circos/02_TE_annotation
python "$fig4/scripts/utils/regulatory.py" /path/to/Gallus_gallus.bGalGal1.mat.broiler.GRCg7b.regulatory_features.gff.gz
python "$fig4/scripts/utils/registry.py" --extended /path/to/extended_pilot
```

上述准备命令用于从源文件重建已附带的注释摘录及扩展模型数据，常规重绘直接使用已核验的摘录。参考资料使用范围限于本图局部区间和派生表。现行论文版本见[当前 Fig. 4 入口](../../figures_current/fig4/)。格式、绘图数据与视觉复核见[验收记录](validation/visual_review.md)。

## v2 · Candidate support and observed functional context

基线 A–G、五个候选组合、RefSeq v106、RepeatMasker 与 Ensembl 2026-08 调控注释保持可追溯。

- A/B 区域图使用 GRCg7b 的 VCF anchors、真实缺失区间和参考序列核验。统计窗口边缘的外部区间标记为覆盖不足。B 两种气候代理地图保留。
- C/D 新增[逐组判读分母](data/v2/candidate_group_denominators.tsv)、ALT 拷贝、实际倍性与缺失率，并与 Fig. 3 的候选偏秩方向及高影响组连通。频率区间以空间块重采样 4,000 次，块内保留整组以及实际倍性计数，报告在已有组集合上的 pooled 比例变化。单组和单品种保留估计和判读分母，缺乏家系相关性模型时省略独立等位拷贝置信区间。
- E [影响范围](output/v2/paper/Fig4E_influence.pdf)相对于保留所有组的偏秩。与既有 PC/K 和单环境对联合 LFMM2 结果并读，偏秩 ρ 和 LFMM2 标准化 β 使用各自量纲。
- F [各 LD 对的分母摘要](data/v2/ld_pair_support.tsv)从成对完整剂量估计 Pearson r²。变异性不足时 r² 未定义，分母仍保留。比较全队列 1,505 只与中国地方鸡 1,326 只。重复环境组合使用同一物理位点的 LD 证据。
- G [实测腹脂 ATAC-seq](data/v2/atac_sources.tsv)使用 GSE255760 六个 GRCg7b 峰集。三个缺失区间均无直接峰重叠，三个位点均有 20 kb 内的近邻峰。资料提供组织及剖面范围内的注释依据。FL/LL 的测序组别来源与每一峰集的散列均可核对。[外部资源与缺项](functional_sources.md)记录 ChIP、组织表达和 eQTL 的状态。

```bash
bash figures/fig4/scripts/fetch_geo_atac.sh runs/geo-atac
bash figures/fig4/scripts/status_geo_atac.sh runs/geo-atac
python figures/fig4/scripts/prepare_atac.py --source runs/geo-atac
python figures/fig4/scripts/plot_support.py --out runs/fig4-v2
```

**中文图注。** A，区域关联与参考序列、基因和窗口边界。B，代理点的 ALT 频率与判读支持。C，原始气候梯度及偏秩调整的组层关联。D，组别、基因型和品种频率，补充 pooled 的空间块区间。E，参数及环境组删除敏感性。F，全队列和中国地方鸡的 ALT 剂量 LD，报告成对有效样本。G，真实缺失断点、注释与 GRCg7b 腹脂 ATAC 峰的邻域。

**English caption.** A, Regional associations, reference sequence, genes and limits of the pilot. B, ALT frequencies and call support at representative coordinates. C, Observed climate gradients and adjusted group-level rank associations. D, Group, genotype and breed frequencies with pooled block-bootstrap intervals. E, Adjustment and omission sensitivity. F, Pairwise ALT dosage LD and called sample sizes in the full cohort and the Chinese indigenous subset. G, Reviewed deletion breakpoints and nearby GRCg7b abdominal-fat ATAC-seq peaks.
