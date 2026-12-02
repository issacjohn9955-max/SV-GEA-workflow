# Scientific Figure System v2

| Figure | Scientific question | Frozen inputs and dependencies |
|---|---|---|
| 1 | How do geographic composition and genome-wide SV structure vary across the cohort? | Fig. 1 audited sample classification, 1,505 frozen genotype IDs, parameter-review PCA |
| 2 | How much climate variation and collinearity is present among the 84 proxy locations? | Frozen group climate, Fig. 1 classification, WorldClim layers and pilot design audit |
| 3 | How sensitive are pilot ALT–environment signals to model and population? | Locked Chr1 pilot, archived extended pilot, Fig. 1 PC scores, Fig. 4 candidate registry |
| 4 | What local population and genomic evidence can be assigned to the pilot candidates? | Five existing ALT–environment combinations, verified GRCg7b anchors and ALT mapping, existing annotation provenance |
| 5 | Does pilot SV frequency improve held-out climate prediction beyond geography and SV PCs? | 84 frozen group responses, 34 blocks, pilot per-group ALT frequencies, archived OOF, audited population categories |

The QC cohort contains 1,523 chickens. The frozen GEA cohort contains 1,505 chickens in 84 environment groups and 34 spatial blocks. Current association and prediction data refer to Chr1:1–10 Mb. The older 1,484-chicken pilot remains archived. The frozen whole-genome panel has 79,200 graph records and 79,173 workflow ALT columns. Method-specific test denominators come from the individual analysis output. Formal genome-wide association results require a separately approved model configuration.

Each release checkpoint records the input scope, the work completed and any outstanding evidence in the figure directory. Published maps use climate proxy coordinates.

## 现行目录与新旧变化

```text
figures/
  fig1/             分类、代理地图、全基因组与子群 PCA
  fig2/             气候图、组层诊断与环境 PCA
  fig3/             Pilot GEA、子群和敏感性、正式 Circos 接口
  fig4/             五个候选组合 A–G、区块与 LD 支持、组织峰
  fig5/             折级配置、真实 OOF、空间泛化及证据表
  shared/           颜色、地图、模型数据读取、导出与图件索引
  supplement/       补充、历史和示例入口
figures_current/
  fig1/ … fig5/     按 Figure 的正式论文图入口
  manifest.tsv      资料范围及 PNG、PDF、SVG 路径
  review/           缩略图和视觉审查记录
publication/
  references/       参考文献、许可与论文科研图件接口
```

| 图 | 基线保留 | v2 增量 | 待完成或条件限制 |
|---|---|---|---|
| 1 | 综合地图、针对两套队列的两种选育图和两种群体组成图 | 独立世界与中国地图、全基因组三对 PCA、地方鸡投影和独立 Chr1-excluded 子群 PCA、解释率 | 正式发表地图边界审图 |
| 2 | 五气候图及 B–E | 统一地图范围和来源、分层分布、Spearman、显式模型 VIF、极端环境组溯源、环境 PCA | Fig. 2G 缺完整候选变量筛选记录 |
| 3 | Pilot B–G 和三方法结果 | 各气候 LFMM2 单图、PC/K 与证据矩阵、候选组/块影响、全基因组与 LOCO 对照、地方鸡偏秩、残余空间相关诊断 | Fig. 3A 已实现并测试，等待批准的正式统计输入。地方鸡 LFMM2 需单独设计。 |
| 4 | 五个真实候选—环境组合 A–G | 逐组分母及缺失、空间块频率区间、候选影响、LD 成对分母、GRCg7b 腹脂实测 ATAC | 其他组织、可验证组装匹配的 ChIP 峰、ChickenGTEx 基因映射和直接 SV eQTL 仍缺 |
| 5 | 四个历史核岭基线及三种随机森林外层留出对照 | 三个训练折 PCA 模型、四类备选空间/群体划分、完整内外折记录、配对区间、预测残差、ALT 保留频率及候选整合表 | 大区和地方鸡类别留出有效训练不足。逐 ALT 的预测贡献未识别。 |

推荐在论文中以 Fig. 1A/B/C/D、Fig. 2A/F、Fig. 3B/G/H、Fig. 4A/B/G 和 Fig. 5A/B/D 为主。完整品种索引、其余气候和 PC/K 诊断、备选 Fig. 4 组合、子群和影响分析、Fig. 5C/E/F 与逐项证据表适合独立补充或随数据发表。正式全基因组面板待统计输入后确定。图件路径和双语图注见[现行入口](../figures_current/)与[各 Figure README](../figures/)。

## 验收口径

全基因组冻结核对验证 1,505 行样本顺序、7,525 个气候值、坐标映射和 79,200 条 BCF 记录。pilot 有 1,452 条记录、1,451 个 ALT 列。全组偏秩可检验 1,441 个 ALT/环境，LFMM2 为 848 个 ALT/环境，RDA 为 1,301 个 ALT 的联合设计。五个登记候选组合对应三个物理缺失位点。全基因组、pilot 与历史队列分别标注。

图件和分析的详细复现、测试及版本见[发布验收](figure_v2_validation.md)。期刊审图及正式全基因组分析规则另行确认。现行交付按正式论文版组织，汇报版留到最后统一整理。
