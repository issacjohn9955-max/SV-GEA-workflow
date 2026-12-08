# ChickenSV-Transformer v0.1 · Figure Gallery

每张图均由同目录下的 `plot.py` 读取 `data/` 生成，PNG 为 600 DPI。PDF 和 SVG 采用矢量绘制，T5 的密集散点与热图采用高分辨率栅格层。精确统计值见 [results/](../results/)。

## Figure T1 · Model architecture and data processing

**English caption.** A, Observed genotype tokens and artificial masking. B, Implemented local encoder, attention shapes and masked-genotype head. C, Retained loci by chromosome. D, Frequency and original missingness distributions over retained SV loci.

**中文解读。** A 用简短的符号表解释训练目标的位置，C–D 统计真实面板的四个选定区间。B 的形状来自实测模型配置，每只鸡单独切窗，输出可以用于 GT 恢复或池化。

[PNG](../figures/fig_t1/fig_t1.png) · [PDF](../figures/fig_t1/fig_t1.pdf) · [SVG](../figures/fig_t1/fig_t1.svg) · [脚本](../figures/fig_t1/plot.py) · [数据](../figures/fig_t1/data/)

## Figure T2 · Self-supervised training dynamics

**English caption.** A, Training and validation cross-entropy. B, Validation concordance and non-reference concordance (NRC). C, Transformer learning rate and pre-clipping gradient norm. D, Measured token-slot throughput with process peak RSS given in the legend.

**中文解读。** 累计 CPU 时间和墙钟不相等。每轮训练遮蔽变化，验证遮蔽固定。效率分母包含每窗补齐位置及该轮验证成本，内存值是整个进程峰值。

[PNG](../figures/fig_t2/fig_t2.png) · [PDF](../figures/fig_t2/fig_t2.pdf) · [SVG](../figures/fig_t2/fig_t2.svg) · [脚本](../figures/fig_t2/plot.py) · [数据](../figures/fig_t2/data/)

## Figure T3 · Genotype imputation benchmark

**English caption.** A, Pooled test performance and 95% kinship-component bootstrap intervals. B, Genotype concordance by retained fraction. C, NRC by masking mechanism. D, Test reliability after validation-only temperature fitting. E, Row-normalized T1 confusion matrix. F, Test coverage at operating points chosen on validation.

**中文解读。** 曲线为测试诊断，最终阈值基于验证。F 的纵轴是测试接纳比例，同时查看 `main_thresholds.tsv` 中测试实际一致率和 NRC 才能判断阈值迁移效果。R05、R15 和 R30 对应三种随机遮蔽比例。

[PNG](../figures/fig_t3/fig_t3.png) · [PDF](../figures/fig_t3/fig_t3.pdf) · [SVG](../figures/fig_t3/fig_t3.svg) · [脚本](../figures/fig_t3/plot.py) · [数据](../figures/fig_t3/data/)

## Figure T4 · Genomic representation

**English caption.** A–C, Training-fit PCA scores for standardized genotype, randomly initialized encoder and pretrained encoder, respectively. Markers represent bins of test birds with at least three individuals per population bin. D, Rank correlation with unmasked genotype missingness.

**中文解读。** 三个坐标系各自拟合，轴的正负和数值尺度可变化。点的大小表示分箱实际鸡数，小样本格不绘制。分类值来自前五维的训练质心测试，不是用图上分箱回归的结果。

[PNG](../figures/fig_t4/fig_t4.png) · [PDF](../figures/fig_t4/fig_t4.pdf) · [SVG](../figures/fig_t4/fig_t4.svg) · [脚本](../figures/fig_t4/plot.py) · [数据](../figures/fig_t4/data/)

## Figure T5 · Attention and genetic dependency

**English caption.** A–B, Head- and layer-averaged attention and pairwise observed dosage LD for the predetermined Chr22 window. C, Symmetrized attention versus pair distance. D, Rank correlations with distance and observed LD for every head and layer across the four predetermined windows.

**中文解读。** Window 是从零开始的可复现索引。所有层头诊断和真实 LD 矩阵均保存。点只是描述性位置对，不能当作独立生物学重复或功能证据。

[PNG](../figures/fig_t5/fig_t5.png) · [PDF](../figures/fig_t5/fig_t5.pdf) · [SVG](../figures/fig_t5/fig_t5.svg) · [脚本](../figures/fig_t5/plot.py) · [数据](../figures/fig_t5/data/)

## Figure T6 · Environmental prediction

**English caption.** A, Group-level OOF R² across spatially held-out blocks. B, Binned observed and predicted BIO1. C, Mean held-out fold deviations. D, OOF RMSE change after adding pretrained representations to geography.

**中文解读。** 每折编码器单独拟合，环境预测的独立单位是环境组。BIO1 散点用实际观测值分位箱汇总。D 负值是误差下降，仍须结合三个空间折和其他环境模型看稳定性。

[PNG](../figures/fig_t6/fig_t6.png) · [PDF](../figures/fig_t6/fig_t6.pdf) · [SVG](../figures/fig_t6/fig_t6.svg) · [脚本](../figures/fig_t6/plot.py) · [数据](../figures/fig_t6/data/)

## Figure T7 · Ablation and limitations

**English caption.** A–B, Paired test concordance and NRC differences, with 95% component bootstrap intervals. C, T1 scores across training MAF strata. D, Counts of off-diagonal T1 miscalls from observed test genotypes.

**中文解读。** 物理编码消融同时去除绝对坐标、相邻 bp 距离与注意力距离偏置，故无法分别归因到三种特征。上下文置乱保留真实缺失格局与各位点频率，破坏个体内联配。窗口长度尚未系统比较。

[PNG](../figures/fig_t7/fig_t7.png) · [PDF](../figures/fig_t7/fig_t7.pdf) · [SVG](../figures/fig_t7/fig_t7.svg) · [脚本](../figures/fig_t7/plot.py) · [数据](../figures/fig_t7/data/)
