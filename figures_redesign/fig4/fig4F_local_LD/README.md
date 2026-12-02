# Fig. 4F · Local ALT-dosage linkage disequilibrium

- [SV000001443_A1 × BIO18](output/pilot/SV000001443_A1__BIO18/)
- [SV000000026_A1 × BIO3](output/pilot/SV000000026_A1__BIO3/)
- [SV000000026_A1 × BIO15](output/pilot/SV000000026_A1__BIO15/)
- [SV000001444_A1 × BIO15](output/pilot/SV000001444_A1__BIO15/)
- [SV000001444_A1 × BIO18](output/pilot/SV000001444_A1__BIO18/)

每个组合提供 ld_all, ld_chinese_indigenous 的论文 PNG/PDF/SVG 和 PPT PNG。组合间的来源、参数和候选级统计见[总说明](../README.md)及[候选清单](../shared/candidate_registry.tsv)。

## 图注 · Caption

**中文。** 在目标 VCF 锚点上下游 100 kb，计算当前 LFMM2 完整个体剂量表 ALT 列两两 Pearson r²。使用全队列及按品种对照表识别的中国地方鸡子集。三角图的格宽反映锚点之间的物理距离。菱形标记目标 ALT。灰色表示未定义 r²。所有 ALT 对的有效样本数见派生表。群体结构、物理距离和局部连锁都可影响剂量相关性。

**English.** The upper triangles report pairwise squared Pearson correlation of complete-case LFMM2 ALT dosages within ±100 kb. Versions use the frozen cohort and the audited Chinese indigenous subset. Cell widths reflect anchor spacing, the diamond marks the focal ALT, and gray indicates undefined r². Pairwise sample counts, graph record IDs and ALT indices are retained. Population structure, physical distance and local linkage can all influence dosage correlations.

## 复现与验证

从 Fig. 4 目录运行 `python fig4F_local_LD/scripts/plot.py`。若只重绘主候选，追加 `--locus SV000001443_A1 --environment BIO18`。

[派生表](data/) · [验证记录](validation/) · [输入检查点](validation/inputs.json) · [输出验证](validation/outputs.json)
