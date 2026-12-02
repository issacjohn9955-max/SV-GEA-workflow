---
title: "鸡结构变异与环境关联"
subtitle: "冻结队列 · 10 Mb试跑 · 可复用分析与制图"
date: "2026-12-02"
---

## 汇报范围

本阶段冻结 1,505 只分析面板；1,523 只通过分型审核。区域关联结果来自第 1 号染色体前 10 Mb。

## 个体、分型与环境如何对齐

从 1,757 个登记记录中保留 1,523 只。5 只环境地点未定，13 只所在小组低于阈值。1,505 只对应 84 个代理点、34 个空间区块。BCF 顺序、逐只环境字段和代理点来源都已核对。

## 三类关联加空间预测

偏秩相关用实测组频率检验单气候。偏 RDA 把五气候一起入模并按区块置换。LFMM2 使用完整个体剂量，比较单环境、联合环境和潜在因子 K。空间预测使用嵌套区块交叉验证。

## 结果口径与后续替换

RDA 在 PC3、PC5、PC10 下整体 P 分别为 0.160、0.085、0.105。区间结果用于验收。全范围关联完成后，替换输入目录、重新绘图、拼接主图，再同步更新正文中的数值与解释。

## 主图 1 · 队列有哪些鸡

样本数量、地区与品种型分类、世界及中国代理分布。地图编号见品种名录。

![](../examples/main/Figure_01.png){width=8.9in}

## 主图 2 · 环境和分型是否可用

先看变量分布和相关性，再展示 SV 结构、三种矩阵的可用位点和调整项 VIF。

![](../examples/main/Figure_02.png){width=8.9in}

## 主图 3 · 单变量与潜因子证据

展示偏秩相关和 LFMM2 扫描、校准、K 敏感性和同批个体单／联合模型差异。

![](../examples/main/Figure_03.png){width=8.9in}

## 主图 4 · 联合环境模型及候选范围

展示 RDA 排序、整体置换、约束轴门控与跨方法检验交集。

![](../examples/main/Figure_04.png){width=8.9in}

## 主图 5 · 空间留出预测

在相同外层留出区块比较均值、地理、SV 和联合输入。区块预测仅评估泛化。

![](../examples/main/Figure_05.png){width=8.9in}

## 01 · Cohort and eligibility

1,523 只分型合格，1,518 只有完整气候，1,505 只进入当前共同分析。

![](../examples/panels/01_cohort.png){height=4.25in}

## 02 · Breed category totals

按明确登记名称做展示分类。代码行保留原代码，未按代理坐标猜测品种。

![](../examples/panels/02_categories.png){height=4.25in}

## 03 · World proxy locations

底图显示区域气候代理点。编号与品种名录对应，无法定位的个体仍计入品种统计。

![](../examples/panels/03_world.png){height=4.25in}

## 04 · China proxy detail

中国与邻近地区的代理点。密集点用统一品种编号与右侧名录核查。

![](../examples/panels/04_china.png){height=4.25in}

## 05 · Breed roster

列出 94 个登记标签的英文显示名、编号和个体数。相同品种对应多个气候点时沿用同一编号。

![](../examples/panels/05_breed_roster.png){height=4.25in}

## 06 · Climate distributions

对 84 个代理点等权计算，五个气候变量统一标准化用于并排展示。

![](../examples/panels/06_climate.png){height=4.25in}

## 07 · Climate correlations

Pearson 相关用于判断气候变量间冗余，后续结论仍以预设模型为准。

![](../examples/panels/07_correlation.png){height=4.25in}

## 08 · SV principal components

SV PCA 的点为个体，颜色编码 BIO3。此示例来自 10 Mb 区间。

![](../examples/panels/08_pca.png){height=4.25in}

## 09 · Allele testability

入模 ALT 列数依方法缺失处理和频率变异规则而异。

![](../examples/panels/09_callability.png){height=4.25in}

## 10 · Covariate collinearity

VIF 对组或个体层显式模型设计计算。虚线标记 VIF = 5。

![](../examples/panels/10_vif.png){height=4.25in}

## 11 · Partial rank association

横轴为 10 Mb 区间的物理位置。测试使用实际可估计的环境组。

![](../examples/panels/11_rank.png){height=4.25in}

## 12 · LFMM2 association

红点表示同一环境校正后 q < 0.05 的等位列，须结合校准和结构解读。

![](../examples/panels/12_lfmm.png){height=4.25in}

## 13 · LFMM2 calibration

黑线表示零假设参考，观察值为基因组控制校正 P。

![](../examples/panels/13_qq.png){height=4.25in}

## 14 · LFMM2 K sensitivity

在相同 PC3 和队列下比较联合 LFMM2 潜在维数 K = 3、5、10。

![](../examples/panels/14_k.png){height=4.25in}

## 15 · Single versus joint LFMM2

在 K = 5 的同一批个体、位点上对比标准化效应。

![](../examples/panels/15_paired.png){height=4.25in}

## 16 · Partial RDA ordination

点和箭头分别是环境组排序分数和环境项方向。

![](../examples/panels/16_rda.png){height=4.25in}

## 17 · RDA global permutation tests

按区块限制的整体置换检验。三套 PC 的 P 均未通过 0.05 门控。

![](../examples/panels/17_rda_tests.png){height=4.25in}

## 18 · Constraint axes and gates

候选识别须先通过整体检验，再评估校正后的轴。

![](../examples/panels/18_rda_load.png){height=4.25in}

## 19 · Cross-method test denominator

偏相关、LFMM2 和共同可估位点数按环境逐项报告。

![](../examples/panels/19_support.png){height=4.25in}

## 20 · Spatial prediction error

按区块留出评估。BIO3 的地理＋SV 岭模型 MAE 约 4.44。

![](../examples/panels/20_ml.png){height=4.25in}

## 21 · Spatially held-out predictions

每个点在拟合中来自该点所在区块之外的训练数据。

![](../examples/panels/21_pred.png){height=4.25in}

## 22 · Spatial holdout design

外层留出 34 个空间区块，每个环境组作为一个预测单元。

![](../examples/panels/22_blocks.png){height=4.25in}

## 23 · Random forest benchmark

在相同外层区块做非线性对照，仅用训练组筛选 SV 特征。

![](../examples/panels/23_forest.png){height=4.25in}

## 全球英文名标注图

引线连接英文品种或原登记代码与环境代理坐标。同坐标多品种共用一处点位。

![](../examples/atlas/01_global_named.png){height=4.25in}

## 西南地区英文名标注图

引线连接英文品种或原登记代码与环境代理坐标。同坐标多品种共用一处点位。

![](../examples/atlas/02_southwest_named.png){height=4.25in}

## 西部和西北地区英文名标注图

引线连接英文品种或原登记代码与环境代理坐标。同坐标多品种共用一处点位。

![](../examples/atlas/03_west_named.png){height=4.25in}

## 南部和东部地区英文名标注图

引线连接英文品种或原登记代码与环境代理坐标。同坐标多品种共用一处点位。

![](../examples/atlas/04_east_south_named.png){height=4.25in}

## 北部和东北地区英文名标注图

引线连接英文品种或原登记代码与环境代理坐标。同坐标多品种共用一处点位。

![](../examples/atlas/05_north_named.png){height=4.25in}
