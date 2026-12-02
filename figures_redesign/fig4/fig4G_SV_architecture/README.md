# Fig. 4G · SV breakpoints and annotated reference features

- [SV000001443_A1 × BIO18](output/pilot/SV000001443_A1__BIO18/)
- [SV000000026_A1 × BIO3](output/pilot/SV000000026_A1__BIO3/)
- [SV000000026_A1 × BIO15](output/pilot/SV000000026_A1__BIO15/)
- [SV000001444_A1 × BIO15](output/pilot/SV000001444_A1__BIO15/)
- [SV000001444_A1 × BIO18](output/pilot/SV000001444_A1__BIO18/)

每个组合提供 architecture、regulatory_context 的论文 PNG/PDF/SVG 和 PPT PNG。组合间的来源、参数和候选级统计见[总说明](../README.md)及[候选清单](../shared/candidate_registry.tsv)。

## 图注 · Caption

**中文。** 在共同的 GRCg7b 轴上绘制两个等位基因的参考对应位置。深红色实块为 REF 中由 ALT 缺失的碱基，ALT 线以缺失边界相接的拓扑表示。基因轨道使用 RefSeq Release 106，优先显示 RefSeq curated coding 转录本，其余选择最长的已记录模型。RepeatMasker 轨道显示同组装的参考重复拷贝。注释表保存候选删除区和各基因、转录本、外显子及重复区间的重叠。G2 叠加 Ensembl Regulation 2026-08 的参考调控注释，报告与缺失碱基的交集或最近距离。EMAR 表示具组蛋白修饰证据的可及区。逐组织信号和表达证据待补充。

**English.** Reference and ALT paths are aligned to the same GRCg7b axis. The dark red REF block is the sequence absent from ALT, whose joining flanks are shown against the reference coordinates. RefSeq Release 106 models preferentially show curated coding transcripts, with the longest recorded transcript used otherwise. RepeatMasker tracks show reference-repeat copies in the same assembly. The table records overlaps with genes, transcripts, exons and repeat intervals. G2 shows reference regulatory annotations from Ensembl Regulation 2026-08 and reports overlaps or distance to the nearest annotated feature. EMAR denotes an epigenetically modified accessible region. Tissue-specific signal and expression evidence are pending.

## 复现与验证

从 Fig. 4 目录运行 `python fig4G_SV_architecture/scripts/plot.py`。若只重绘主候选，追加 `--locus SV000001443_A1 --environment BIO18`。

[派生表](data/) · [验证记录](validation/) · [输入检查点](validation/inputs.json) · [输出验证](validation/outputs.json)
