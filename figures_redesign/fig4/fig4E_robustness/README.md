# Fig. 4E · Sensitivity of candidate LFMM2 associations

- [SV000001443_A1 × BIO18](output/pilot/SV000001443_A1__BIO18/)
- [SV000000026_A1 × BIO3](output/pilot/SV000000026_A1__BIO3/)
- [SV000000026_A1 × BIO15](output/pilot/SV000000026_A1__BIO15/)
- [SV000001444_A1 × BIO15](output/pilot/SV000001444_A1__BIO15/)
- [SV000001444_A1 × BIO18](output/pilot/SV000001444_A1__BIO18/)

每个组合提供 lfmm_robustness, extended_sensitivity 的论文 PNG/PDF/SVG 和 PPT PNG。组合间的来源、参数和候选级统计见[总说明](../README.md)及[候选清单](../shared/candidate_registry.tsv)。

## 图注 · Caption

**中文。** E1 比较联合环境 LFMM2 的 PC3、PC5 和 PC10。β 是每增加 1 个环境标准差的 ALT 剂量变化。误差线为在估计隐因子条件下的 95% OLS t 区间，通过原始 β/统计量和残差自由度复算。表中列出校准 P、BH q、n、λ 与 K。E2 固定 PC3，比较联合模型 K=3、5、10 及单环境 K=5。各模型依赖同一队列。

**English.** E1 compares joint-environment LFMM2 specifications with PC3, PC5 and PC10. Beta is the change in ALT dosage for a one-standard-deviation change in climate. Bars are conditional 95% OLS t intervals obtained from the reported coefficient-to-statistic ratio and residual degrees of freedom. The table reports genomic-control P, BH q, sample size, genomic inflation and latent K. E2 compares joint K=3, 5, 10 and single-environment K=5 with PC3 fixed. The models reuse the same cohort.

## 复现与验证

从 Fig. 4 目录运行 `python fig4E_robustness/scripts/plot.py`。若只重绘主候选，追加 `--locus SV000001443_A1 --environment BIO18`。

[派生表](data/) · [验证记录](validation/) · [输入检查点](validation/inputs.json) · [输出验证](validation/outputs.json)
