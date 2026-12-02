# Fig. 4C · Allele frequency and environmental gradient

- [SV000001443_A1 × BIO18](output/pilot/SV000001443_A1__BIO18/)
- [SV000000026_A1 × BIO3](output/pilot/SV000000026_A1__BIO3/)
- [SV000000026_A1 × BIO15](output/pilot/SV000000026_A1__BIO15/)
- [SV000001444_A1 × BIO15](output/pilot/SV000001444_A1__BIO15/)
- [SV000001444_A1 × BIO18](output/pilot/SV000001444_A1__BIO18/)

每个组合提供 raw_gradient, partial_rank 的论文 PNG/PDF/SVG 和 PPT PNG。组合间的来源、参数和候选级统计见[总说明](../README.md)及[候选清单](../shared/candidate_registry.tsv)。

## 图注 · Caption

**中文。** C1 使用原始气候变量和各环境组的目标 ALT 频率，边际直方图表示环境组数。线是按组等权的描述性 OLS 拟合。C2 分别绘制 PC3、PC5、PC10 的偏秩残差，按原模型控制 PC、经度和纬度。ρ 与原始 P 逐一复算核对，q 取对应试跑检验家族。点面积与有效分型个体数成正比。

**English.** C1 shows observed group ALT frequency on the original climate scale. Marginal histograms count groups, and the line is an unweighted descriptive OLS fit. C2 shows separate residual-rank scatterplots after PC3, PC5 or PC10 and longitude and latitude adjustment. Plotted rho and nominal P were verified against the original test. BH q values come from the corresponding pilot test families. Point area is proportional to the number of called chickens.

## 复现与验证

从 Fig. 4 目录运行 `python fig4C_environmental_gradient/scripts/plot.py`。若只重绘主候选，追加 `--locus SV000001443_A1 --environment BIO18`。

[派生表](data/) · [验证记录](validation/) · [输入检查点](validation/inputs.json) · [输出验证](validation/outputs.json)
