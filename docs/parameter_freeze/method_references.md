# 方法学文献研读

| 研究 | 与本轮有关的原始方法 | 用于本项目的范围 |
| --- | --- | --- |
| [Yang et al. 2026](https://doi.org/10.1038/s41467-026-75219-x) | 第 3–4 页和补图 3–4 使用 PanGenie 获得 SV 基因型，采用训练样本自行定相的参考面板，重复留出样本后遮蔽部分记录。其 SV 自填充阶段采用 Beagle 5.4，按 DEL、INS、COMPLEX 及 REF、ALT、HET、HOM 统计 RTG precision、sensitivity 和 F1。第 11 页说明过滤、抽样情景与评价工具。正文结果和一般方法所列的遮蔽比例覆盖不同实验，须核对相应补表。 | 验证设计与分层依据。其单品种参考、VCF 拆解和 RTG 比对定义与本研究的同队列逐细胞 GT 对比有别。牛研究的 F1 和 DR² 阈值不移用于鸡。软件 DR² 属估计质量，经验剂量 r² 按留出真值重算。 |
| [Chen et al. 2021](https://doi.org/10.3390/ani11020541) | 第 2.3 节在 478 头牛中做五折品种队列交叉验证，测试折 SV 作为缺失，比较 FImpute 2.2 与 Eagle 2.3 加 Minimac3。改变 SNP 密度、SV 代表坐标与频率构成，分析对填充质量的影响。 | 稀有事件、局部覆盖和跨队列评估方法的参考。SNP 辅助流程留作后续比较。 |
| [Frichot & François 2015](https://doi.org/10.1111/2041-210X.12382) | LEA 的工作分结构估计和环境关联两步。PCA、sNMF 与 LFMM 各有独立用途，文章介绍第一代 Gibbs LFMM 的 K 和基因组控制。 | 支持用多重证据审查结构与校准。原文第一代 LFMM 的重复计算与 LFMM2 的确定性岭拟合有别。 |
| [Caye et al. 2019](https://doi.org/10.1093/molbev/msz008) | 式 1–5 以低秩混杂矩阵和协变量效应解释基因型，并通过岭变换及 SVD 得到 LFMM2。用显式环境预测项拟合，再在包含估计隐因子的模型中检验。论文展示因子结构、假阳性和功效诊断。 | 复用样本 Gram 特征分解可以保留同一数学解。真实数据上和原 LEA 解逐配置比对，显式 PC 与潜在因子均进入测试模型。 |
| [Beagle 5.5](https://faculty.washington.edu/browning/beagle/beagle_5.5_17Dec24.pdf) | 无外部参考面板时在已分型标记上做定相，缺失 GT 随定相填充。GP 和 DS 的专门输出项用于未分型标记填充。 | 支持 5.5 作为算法比较。通过程序实测核对输出内容。 |
| [LEA 手册](https://bioconductor.org/packages/release/bioc/html/LEA.html) | 观测基因型完整矩阵、显式环境矩阵、K 和正则参数是 LFMM2 输入。 | 完整、可变 ALT 作为 LFMM2 分母，RDA 与偏秩沿用组层各自可检验分母。 |
| [Groenen et al. 2009](https://genome.cshlp.org/content/19/3/510) | 鸡连锁图谱显示显著的染色体和局部重组率差异。 | GRCg7b 兼容、可追溯的整套参考图谱未获验证。本轮 1、3 cM/Mb 只作 Beagle 敏感性近似。 |

Chen 和 Yang 的 [CC BY 全文及校验](../../publication/references/) 已归档。Caye PDF 与当前及备份版本的同一原版文件校验后继续复用。论文图表内的个别第三方素材依其原许可使用。

历史参考仓库 [SV-GEA-workflow-backup-20261202](https://github.com/issacjohn9955-max/SV-GEA-workflow-backup-20261202/tree/e2362333bd48cdcf9a23c939ebfd85860b3b4a6e/publication) 为只读参考。固定提交含参考范文 Markdown/DOCX、中文汇报 Markdown/PPTX 及对应脚本。历史绘图参考 [Figures](https://github.com/issacjohn9955-max/Figures) 和 [figures1123](https://github.com/issacjohn9955-max/figures1123) 已核对仓库入口和主分支提交，科研图件使用项目既有样式。
