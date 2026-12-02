# SV 自填充与参数选择补充图

[论文版与投影版文件索引](manifest.tsv) · [阶段报告及数据](../../../docs/parameter_freeze/README.md)

| 图件 | 中文图注 | English caption |
| --- | --- | --- |
| imputation_validation | A 为四条代表性染色体的随机遮蔽压力实验，线为染色体×随机种子均值，误差线为标准差。B 为全常染色体独立结构化遮蔽的按染色体平均准确率–覆盖率曲线和最终合并接纳点。C 为含弃权的行百分比混淆矩阵。D 按群体给出接纳比例与接纳后 GT 一致率。 | A, means and standard deviations across chromosome-by-seed runs in the masking stress test. B, chromosome-mean accuracy–coverage curves and the pooled selective-call rule. C, row-normalized genotype confusion matrix including abstentions. D, acceptance and post-filter exact concordance by population. |
| panel_qc | A 为全部 1,505 只鸡的原始个体缺失率分布。B 为每条常染色体接纳的自然缺失 GT。C、D 为 5,214 条实际填充记录的 ALT 频率差和缺失率。 | A, original sample-level call missingness across all 1,505 chickens. B, accepted GT by autosome. C and D, ALT-frequency shift and missingness for the 5,214 records with edited GT. |
| genomewide_pca、pca_pairs | 同一份剪枝后的 41,563 个常染色体 SV 标记与 1,505 只鸡。点代表个体，颜色按现有群体分类。PC5 和 PC10 由同一分解截取。碎石图标出单 PC 和累计解释率。 | PCA for 1,505 chickens at 41,563 pruned autosomal SV markers. Points are individuals and colors indicate the recorded population categories. PC5 and PC10 are nested in the same decomposition. The scree panel gives individual and cumulative PVE. |
| pc_comparison | PC5 和 PC10 对比。偏秩以环境组为单位，LFMM2 以个体为单位并临时固定 K=5。RDA 以五折空间块留出比较群体频率预测。零假设按 84 个环境组共同赋值。 | PC5 and PC10 comparison. Partial rank uses environmental groups and the individual-level LFMM2 uses K=5 for both PC settings. RDA prediction is evaluated in five held-out spatial block folds. The null simulations share each environmental value within a group. |
| lfmm_qq | 50,472 个完整且可变 ALT 上，五项环境变量的原始与基因组控制后 QQ。曲线对应三组实际诊断配置。 | Raw and genomic-control QQ plots for the five environmental variables across 50,472 complete and variable ALT features. Lines indicate the displayed diagnostic specifications. |
| pc_k_sensitivity | PC×K 联合复核。A 为名义 5% 原始假阳性率，B 为全零假设下至少一个 BH 显著结果的检验族比例。C 在匹配经验零假设拒绝率下比较效应恢复。D 表示与未显式调整 PC11–PC20 的残余相关。 | Joint sensitivity to PC and K. A, raw false-positive rate at nominal 5%. B, fraction of test families with any BH rejection under the global null. C, effect recovery at an empirical matched null size. D, remaining association with PC11–PC20. |
| decision_flow | 从 SV 自填充到正式配置的实际验收状态。橙色标示尾部校准未通过的阶段及依赖该验收的正式配置。 | Workflow acceptance from SV-only prediction to model configuration. Orange identifies the failed tail calibration and the dependent production gate. |

这些图均基于本轮真实基因型和明确标识的空间零假设模拟。诊断关联输出用于选择和验收参数。图中报告可检验分母的详细来源见[统计表](../../../docs/parameter_freeze/data/)。
