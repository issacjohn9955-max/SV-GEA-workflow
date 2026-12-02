# Fig. 3 | SV–environment associations

## 当前数据范围

本次出图使用冻结面板 `chicken_sv_gea_1505_20261202` 的 1,505 只鸡、84 个环境组与五个变量 BIO3、BIO15、BIO18、WIND、SRAD。数据来源为仓库内已完成并归档的 `final_panel_pilot/results/`，试跑窗口为 Chr1 VCF POS 1–10,000,000（1,452 条图结构变异记录）。ALT 位点 ID 与坐标来自 `prepared/marker_catalog.tsv.gz`。样本及分组输入与 `final_panel/` 的冻结表按 SHA-256 核对，准备阶段个体 ID、环境组归属与各组人数另行比对。

冻结 1,505 只队列的正式全基因组关联图待完成，本次提供带 Pilot 标识的 Fig. 3B–G。Fig. 3A 待正式全基因组结果和同一参考组装的染色体长度表就绪后制作。试跑坐标沿用归档 VCF 的 Chr1 位置，无坐标转换。已查看历史 GRCg7b Circos 及其染色体轨道实现，正式绘制前须确认其参考组装与正式 SV 坐标一致。

## 图注

| 面板 | 统计量与图注 |
| --- | --- |
| **B** | 五层 PC3 LFMM2 Manhattan。五个环境变量共享 Chr1 物理坐标与纵轴尺度，纵轴为 −log₁₀(`p_gc`)。按每个环境原检验结果的 BH q ≤ 0.05 突出显著 ALT 位点。 |
| **C** | 每变量一张联合边际散点图。按 `locus` 和 `environment` 一对一匹配两法均可检验的 ALT 位点。横轴为 Partial rank ρ，纵轴为 LFMM2 带符号的 `statistic`，边际直方图计全部匹配位点。颜色标示两法均未达阈值、仅 LFMM2、仅 Partial rank、两法共同支持。 |
| **D** | PC3 partial RDA 原始环境组得分和五条环境向量。点面积正比于组内个体数。按冻结样本和分组匹配 Fig. 1 的分类表，84 组均有唯一类别，颜色继承 Fig. 1。箭头使用同一倍率，以便显示在组得分坐标系上。轴解释率以拟合中的总惯量 `fit$tot.chi` 为分母，计算为轴特征值占约束惯量的份额乘以约束惯量占总惯量的份额。空间区块内置换 199 次，整体 P = 0.16，adjusted R² = 0.0097，本图为描述性排序。 |
| **E** | 固定 LFMM2 K = 5 下的 PC3、PC5、PC10 敏感性。以 ALT locus–environment 组合构建 UpSet 集合。柱高是互斥交集数，热图为两两交集除以并集，和原 `summary/overlap.tsv` 核对。跨 PC 重叠表示同批样本反复检出，独立验证需要另有独立数据。 |
| **F** | 五变量 PC3 LFMM2 QQ 曲线，原始 `p_ols` 与校准后 `p_gc` 共用期望概率位置 `(i − 0.5) / n`，虚线为期望对角线。λ 为校准前 genomic-control lambda，n 为每个变量的实际 LFMM2 检验数。 |
| **G** | 左列为各法及共同可检验的 ALT 位点数，中列为各法在自身可检验集中的显著位点数，右列在共同可检验集合内展示两法各自及共同支持的位点数。RDA 为五环境联合模型，工作流要求整体 P < 0.05 且轴 BH q < 0.05，载荷候选还须通过原载荷筛选。本次无合格轴和载荷候选，RDA 仅报告模型范围与门控状态。跨变量的去重 ALT 位点数及 locus–environment 组合数在 `data/pilot/pc3_evidence_totals.tsv` 分列。 |

## 复现

在仓库根目录以已有 Python 绘图环境运行以下命令。依赖见根目录 `requirements.txt`，生成时使用 Python 3.14、Matplotlib 3.11、pandas 3.0、SciPy 1.18。

```bash
python3 figures/fig3/scripts/plot_pilot.py --out runs/fig3
```

PNG 为 600 dpi，PDF 的文字和坐标轴保留矢量，B 和 C 的背景点栅格化。仓库的图件位于 [`output/pilot/`](output/pilot/)，派生表位于 [`data/pilot/`](data/pilot/)。重绘时在 `--out` 指定路径下创建同一目录结构。后续正式图与派生表分别使用 `output/formal/` 和 `data/formal/`。

脚本使用 `figures/shared/core.py` 的数据读取、`Run`、`marker_coordinates`、P 值转换和 QQ 曲线，并沿用其扫描、边际散点、RDA 及证据图的数据契约。绘图前核对每个环境内的归档 BH q、可检验标识和匹配键，LFMM2 敏感性图核对原 discovery 与 overlap 表。绘图输入均来自已有 TSV/JSON，无需基因型 BCF 或重新拟合模型。

历史呈现参考 `Figures` 仓库的 `fig1_chicken_GRCg7b_circos/`、`fig5_te/`、`gea_marginal_scatter/`、`fig3_rda/`、`fig4_evidence/` 及共享样式；环境配色取自主仓库 Fig. 2。参考论文为 Yuan et al. (2026), Fig. 3, DOI `10.24272/j.issn.2095-8137.2025.592`。Pilot 的 FDR、检验数和证据汇总仅适用于归档窗口。

[图件总览](../../figures_current/fig3/) · [文件校验](validation/SHA256SUMS) · [正式结果状态](output/formal/)

## v2 · Robustness under alternative structure controls

- [Fig. 3A 正式 Circos 接口](output/formal/)使用冻结 BCF 染色体长度和完整 ALT–environment 表，要求提供批准的模型、统计定义、坐标、散列及筛选阈值。正式全基因组结果待输入。回归夹具在临时目录渲染。
- [Fig. 3B 的五个独立扫描](../../figures_current/fig3/)统一物理位置和纵轴比例，使用 LFMM2 的 p_gc 画图，以分环境 BH q ≤ 0.05 标记。数字沿用候选注册表。Fig. 3C 的支持类型仍按同一 ALT–environment 键匹配。Fig. 3D 的 RDA 整体 P 为 0.160、0.085、0.105（PC3、PC5、PC10），后续轴和载荷解释以整体门控为前提。Fig. 3E–G 保留 PC 敏感性、QQ 与动态实际可检验分母。新[校准表](data/v2/lfmm_pc_calibration.tsv)含每环境、每参数的原始 genomic-control λ，即 LFMM2 原始平方统计量中位数除以 χ²₁ 中位数。
- Fig. 3H 的[长格式证据表](data/v2/candidate_evidence_matrix.tsv)保留每项原始效应、p/q 和判定规则。同一环境中分别记录 LFMM2 的 PC/K、单环境配置与偏秩。RDA 总体证据为联合环境结果，门控关闭时逐候选列标注不适用。符号稳定性按逐项规则描述。汇总矩阵仅在颜色上编码状态。
- Fig. 3I 使用 1,326 只审核为中国地方鸡的个体和实际 GEA 组映射。75 个组达到至少 3 只的调用门槛，覆盖 25 个空间区块。子群组频率按实际可用 ALT 拷贝数除以可判读倍性总和计算，至少需要 3 只成功判读。使用排除 Chr1 后独立拟合的 PCA，组内取个体平均得分。报告地理、地理+PC3 和地理+PC5 的子群偏秩结果。全队列诊断对比局部 PC3、全基因组 PC3 和排除 Chr1 的 PC3。[完整结果](data/v2/partial_rank_all_models.tsv.gz)逐列给出 n、nominal P、nominal within-environment BH q 与相应检验分母。空间相关下这些 P/q 用于描述性比较，子群结果用于敏感性分析。
- [候选影响诊断](data/v2/candidate_influence.tsv)按固定的五个登记目标重复删除单环境组或单区块，预先拟合的 PC 作为固定协变量，组秩与回归系数重新估计。旧扩展表入口要求已有偏秩 BH 显著结果，因此为空。空间诊断用对称的 4 近邻图计算经度、纬度、PC 和目标气候秩调整后的频率秩残差 Moran I，仅作描述。候选区间重采样整个空间区块 999 次，保持同一块内各组一起抽样，PC 固定。区间受空间块定义、候选选择与剩余依赖影响。
- [子群覆盖、可检验性及验证](data/v2/)和[冻结 PCA 验证](data/v2/loco_receipt.json)随结果交付。当前子群 LFMM2 未拟合。不同群体的可估性和 LFMM 潜在维度需要单独评估。

```bash
SV_PYTHON=python3 bash figures/fig3/scripts/run_loco_background.sh runs/figure3-pca
bash figures/fig3/scripts/status_loco.sh runs/figure3-pca
python figures/fig3/scripts/analyze_robustness.py --out runs/fig3-v2/data/v2 --loco runs/figure3-pca
python figures/fig3/scripts/plot_robustness.py --out runs/fig3-v2 --data runs/fig3-v2/data/v2
```

**中文图注。** B，相同 Chr1 窗口的五层和独立 LFMM2 扫描。C，同环境的 LFMM2 与偏秩匹配统计。D，受空间限制的偏 RDA 描述图。E，PC 配置的集合交叠与 Jaccard。F，原始和校准 P 的 QQ 诊断。G，方法分母及支持。H，五个候选组合的证据矩阵。I，全队列的三类结构校正与中国地方鸡子群的效应敏感性。

**English caption.** B, Combined and separate LFMM2 scans of the frozen Chr1 pilot. C, Matched LFMM2 and partial-rank statistics within the same climate variable. D, Descriptive partial RDA with block-restricted permutations. E, Discovery intersections and Jaccard similarity across PC configurations. F, Raw and calibrated QQ diagnostics. G, Method-specific denominators and evidence. H, Evidence matrix for five registered ALT–environment combinations. I, Partial rank under alternative structure adjustment and the independently fitted Chinese indigenous subgroup projection.
