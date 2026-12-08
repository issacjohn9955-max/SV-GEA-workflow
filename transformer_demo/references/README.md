# 00　原始研究与设计依据

## 阅读范围

以下记录区分获取原文、实际核读正文节段和已核对摘要。表内没有把获取入口等同于读完全文，也没有把官方代码库可访问等同于成功复现。补充材料与官方实现按下文注明的范围核对。

| 研究 | 作者与 DOI | 证据范围 | 对 Demo 的启发 |
|---|---|---|---|
| STICI: Split-Transformer with integrated convolutions for genotype imputation | Mohammad Erfan Mowlaei, Chong Li, Oveis Jamialahmadi, Raquel Dias, Junjie Chen, Benyamin Jamialahmadi, Timothy Richard Rebbeck, Vincenzo Carnevale, Sudhir Kumar, Xinghua Shi · 10.1038/s41467-025-56273-3 | 正文可读，核读摘要、架构、遮蔽与代码段，补充 PDF 和软件复现实验待核 | 分块计算、多尺度卷积和分类嵌入适合填充。论文的重叠块和定相路径与本项目的固定窗口及未定相二倍体剂量分别记录。 |
| A Self-Supervised Pre-Trained Transformer Model for Accurate Genomic Prediction of Swine Phenotypes | Weixi Xiang, Zhaoxin Li, Qixin Sun, Xiujuan Chai, Tan Sun · 10.3390/ani15172485 | 正文可读，核读方法和结果相关节段，作者承诺发布代码，论文数据声明无仓库地址 | 猪研究的 6-mer 单位是相邻 SNP 组成的编码，训练用交叉熵恢复遮蔽单元。这里每个 SV 单独编码，保留三分类输出和物理距离不均匀性。 |
| 基于染色体编码的多头自注意力模型进行大白猪生长性状表型的基因组预测（ChrFormer） | 周文譞、赵真坚、陈栋、崔晟頔、王俊戈、陈子旸、禹世欣、陈佳苗、周垚茜、黄润杰、唐国庆 · 10.16288/j.yczz.25-228 | 期刊摘要、网络图注及结果表可核对，完整方法及补充材料尚未核读，官方实现未确认 | 染色体级聚合与多头注意力可服务于监督表型回归。Demo 先用简单池化，避免在小环境样本上增加自由度。 |
| Leveraging weighted embedding and Transformer architecture to improve phenotype prediction of complex traits for crops（GP-WAITER） | Jing Li、Linfeng Yu、Mengfan Li 等 · 10.1038/s41467-026-71035-5 | 正文可读，核对 Results、Methods 和 Code availability，未逐项核读补充材料 | GWAS 权重引导 CNN–Transformer 进行监督预测。环境标签和 GWAS 权重不进入本 Demo 的基因型预训练。 |
| Nucleotide Transformer: building and evaluating robust foundation models for human genomics | Hugo Dalla-Torre、Liam Gonzalez、Javier Mendoza-Revilla 等 · 10.1038/s41592-024-02523-z | 已核对出版方摘要与 6-mer/MLM 方法节录，未完成整篇核读或补充材料审核 | DNA 6-mer 由连续碱基组成，基因型窗口由多个真实 SV 组成。两者都可构建遮蔽任务，训练标签、坐标和解释层级各异。 |
| Annotating the genome at single-nucleotide resolution with DNA foundation models（SegmentNT） | Bernardo P. de Almeida 等 · 10.1038/s41592-025-02881-2 | 已核对 PDF 摘要、标签定义及微调节录，未完成整篇核读或补充材料审核 | 将编码器表征映射到逐碱基功能类别。可作为鸡 REF/ALT 功能探索的候选路线，需要鸡功能注释独立验证。 |

## 从原文过渡到可验证的假设

- 物理距离和位点排名表达不同信息。两个相邻 SV 可能隔 50 bp，也可能隔 500 kb。连续坐标、距离偏置和窗口索引分别承担不同任务。
- 双向注意力允许缺口两侧的基因型进入上下文。人工遮蔽是监督信号的来源，最初的缺失没有已知 GT，无权参与训练损失。
- 仅有总体一致率时，常见基因型可主导结论。逐类指标、非参考一致率、分层结果和置信度覆盖率是主要验收依据。
- 校准与选择性预测是两个步骤。用验证集拟合概率温度或选择阈值，再将同一规则应用到锁定的测试集。低置信群体和实际缺失的行为需要分别报告。
- 表征可从位点经窗口、染色体到个体逐层聚合。迁移是否有用必须相对随机权重和同等正则化的 PCA 基线判断。

## 原始来源

- [STICI 正文](https://pmc.ncbi.nlm.nih.gov/articles/PMC11785734/) · [官方代码](https://github.com/shilab/STICI) · [归档版本](https://doi.org/10.5281/zenodo.14451462)
- [猪自监督预训练正文](https://www.mdpi.com/2076-2615/15/17/2485)
- [ChrFormer 期刊页](https://www.chinagene.cn/CN/10.16288/j.yczz.25-228)
- [GP-WAITER 正文](https://pmc.ncbi.nlm.nih.gov/articles/PMC13184333/) · [官方代码](https://github.com/snowo-w/GP-WAITER)
- [Nucleotide Transformer 出版方](https://www.nature.com/articles/s41592-024-02523-z) · [官方代码](https://github.com/instadeepai/nucleotide-transformer)
- [SegmentNT 出版方](https://www.nature.com/articles/s41592-025-02881-2) · [官方文档](https://github.com/instadeepai/nucleotide-transformer/blob/main/docs/segment_nt.md)
