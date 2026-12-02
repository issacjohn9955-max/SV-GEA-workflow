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
