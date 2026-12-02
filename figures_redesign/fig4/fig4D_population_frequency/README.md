# Fig. 4D · Environment-group and breed frequencies

- [SV000001443_A1 × BIO18](output/pilot/SV000001443_A1__BIO18/)
- [SV000000026_A1 × BIO3](output/pilot/SV000000026_A1__BIO3/)
- [SV000000026_A1 × BIO15](output/pilot/SV000000026_A1__BIO15/)
- [SV000001444_A1 × BIO15](output/pilot/SV000001444_A1__BIO15/)
- [SV000001444_A1 × BIO18](output/pilot/SV000001444_A1__BIO18/)

每个组合提供 group_alleles, group_genotypes, breed_frequency 的论文 PNG/PDF/SVG 和 PPT PNG。组合间的来源、参数和候选级统计见[总说明](../README.md)及[候选清单](../shared/candidate_registry.tsv)。

## 图注 · Caption

**中文。** D1 按候选气候值将 84 个环境组从低到高排序，绘制经倍性加权的 REF、目标 ALT 及存在时的其他 ALT 分数。D2 对相同组绘制由真实 GT 计算的分型比例。三个候选记录均为二等位，候选的全部有效 GT 均为二倍体。D3 通过 Fig. 1 审核对照表按品种标签聚合，用同一品种的有效染色体作频率分母。每行末端为有效分型个体数。

**English.** D1 orders all 84 environmental groups by increasing climate value and shows ploidy-weighted allele fractions. D2 shows observed genotype proportions in the same order. The three candidate records are biallelic and the observed candidate GTs are diploid. D3 pools called chromosomes across groups using the audited Fig. 1 breed-label crosswalk. Row-end numbers count called individuals.

## 复现与验证

从 Fig. 4 目录运行 `python fig4D_population_frequency/scripts/plot.py`。若只重绘主候选，追加 `--locus SV000001443_A1 --environment BIO18`。

[派生表](data/) · [验证记录](validation/) · [输入检查点](validation/inputs.json) · [输出验证](validation/outputs.json)
