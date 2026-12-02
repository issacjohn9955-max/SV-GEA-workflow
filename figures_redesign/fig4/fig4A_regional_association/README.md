# Fig. 4A · Regional association and genomic context

- [SV000001443_A1 × BIO18](output/pilot/SV000001443_A1__BIO18/)
- [SV000000026_A1 × BIO3](output/pilot/SV000000026_A1__BIO3/)
- [SV000000026_A1 × BIO15](output/pilot/SV000000026_A1__BIO15/)
- [SV000001444_A1 × BIO15](output/pilot/SV000001444_A1__BIO15/)
- [SV000001444_A1 × BIO18](output/pilot/SV000001444_A1__BIO18/)

每个组合提供 regional 的论文 PNG/PDF/SVG 和 PPT PNG。组合间的来源、参数和候选级统计见[总说明](../README.md)及[候选清单](../shared/candidate_registry.tsv)。

## 图注 · Caption

**中文。** 以目标 ALT 的 VCF POS 为中心，显示 Chr1 上下游各 100 kb，并在染色体起点截断。前两轨分别为 PC5 LFMM2 的 −log₁₀ 校准 P 和 PC5 偏秩检验的 −log₁₀ 原始 P。气候色实点表示各自方法的 BH q ≤ 0.05，灰点为已检验但未通过阈值的 ALT，轴底短线为未检验 ALT。菱形和虚线标出目标 ALT。其余轨道显示 VCF 参考跨度、目标 ALT 的剂量 r²、RefSeq 转录本与参考重复区间。若窗口超出试跑，斜线标出未分析区间。

**English.** Tracks share a GRCg7b chromosome 1 axis, ±100 kb from the focal VCF anchor and clipped at chromosome start. The top tracks show −log₁₀ of the PC5 LFMM2 genomic-control P and the PC5 partial-rank nominal P. Climate-colored points pass BH q ≤ 0.05 in their method, pale points are tested hits above the threshold, and baseline ticks indicate untested ALT columns. The diamond and guide identify the focal ALT. Lower tracks show VCF reference spans, focal dosage r², RefSeq models and reference-repeat intervals. Hatching indicates any region outside the pilot.

## 复现与验证

从 Fig. 4 目录运行 `python fig4A_regional_association/scripts/plot.py`。若只重绘主候选，追加 `--locus SV000001443_A1 --environment BIO18`。

[派生表](data/) · [验证记录](validation/) · [输入检查点](validation/inputs.json) · [输出验证](validation/outputs.json)
