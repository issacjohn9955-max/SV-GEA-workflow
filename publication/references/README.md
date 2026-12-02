# 项目参考文献库

本目录汇总示范稿直接引用的 **6 篇论文**及服务器文献库。合计 **28 篇独立论文、1 条作者更正和 2 条补充材料**，各有可点击的 DOI 或原始入口。

- [示范稿引用 BibTeX（6 篇）](manuscript-cited.bib)
- [完整 BibTeX（28 篇论文及 1 条更正）](references.bib)
- [文献与补充材料清单（TSV）](catalog.tsv)
- [随仓库保存的 17 份原版 PDF](pdf/) · [PDF SHA-256 清单](SHA256SUMS)

随库 PDF 保留原版，无内容修改。署名、出处和许可逐项列在下方。含 NC 的版本用于本项目非商业学术共享，含 ND 的版本按原版分发。论文许可独立于本仓库的代码许可。未确认可转载的版本提供原始阅读入口。

## 示范稿直接引用

| 文献 | DOI 与阅读入口 | 在本项目中的用途 |
| --- | --- | --- |
| Caye (2019). LFMM 2: Fast and Accurate Inference of Gene-Environment Associations in Genome-Wide Studies | [DOI](https://doi.org/10.1093/molbev/msz008) · [原版 PDF](pdf/caye_lfmm2.pdf) · [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/) | 当前实际使用的 GEA 算法第二版（隐因子混合模型），LFMM 参数交付的依据 |
| Fick (2017). WorldClim 2: new 1‐km spatial resolution climate surfaces for global land areas | [DOI](https://doi.org/10.1002/joc.5086) · [作者提供的 PDF](https://fickse.github.io/files/Fick_International_Journal_of_Climatology_2017.pdf) | 气候变量的 WorldClim 方法。 |
| Forester (2018). Comparing methods for detecting multilocus adaptation with multivariate genotype–environment associations | [DOI](https://doi.org/10.1111/mec.14584) | RDA 与 LFMM 等 GEA 方法的横向比较与适用条件，方法选型依据 |
| Roberts (2017). Cross‐validation strategies for data with temporal, spatial, hierarchical, or phylogenetic structure | [DOI](https://doi.org/10.1111/ecog.02881) · [弗赖堡大学全文](https://www.biom.uni-freiburg.de/mitarbeiter/dormann/roberts-et-al-2017-ecography.pdf/at_download/file) | 按空间区块进行留出验证的依据。 |
| Wang (2020). 863 genomes reveal the origin and domestication of chicken | [DOI](https://doi.org/10.1038/s41422-020-0349-y) · [PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC7395088/) | 原鸡物种/亚种来源、样本地点、灰原鸡动物园样本证据 |
| Zhao (2025). Genome-environment association analysis reveals climate-driven adaptation of chickens | [DOI](https://doi.org/10.1186/s12711-025-00989-9) · [原版 PDF](pdf/zhao_chicken_climate_gea.pdf) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) | RDA/LFMM/Samβada 基因层面整合、候选 SNP 和 EHH；不等同同位点同变量交集 |

## 本地文献库补充阅读与更正

| 文献 | DOI 与阅读入口 | 在本项目中的用途 |
| --- | --- | --- |
| Feng (2026). High-quality pig pan-genome resources illuminate centromere evolution and enhance genotype–phenotype mapping | [DOI](https://doi.org/10.1038/s41588-026-02829-y) · [原版 PDF](pdf/feng_pig_pangenome.pdf) · [CC BY-NC-ND 4.0](https://creativecommons.org/licenses/by-nc-nd/4.0/) | 猪泛基因组资源（3 个 T2T + 16 个高质量组装），着丝粒重定位与基因型-表型映射；泛基因组衔接 GWAS 的资源范式 |
| Frichot (2013). Testing for Associations between Loci and Environmental Gradients Using Latent Factor Mixed Models | [DOI](https://doi.org/10.1093/molbev/mst063) · [原版 PDF](pdf/frichot_lfmm.pdf) · [CC BY-NC 3.0](https://creativecommons.org/licenses/by-nc/3.0/) | LFMM 原始方法论文；隐因子与群体结构校正的出发点 |
| Gheyas (2021). Integrated Environmental and Genomic Analysis Reveals the Drivers of Local Adaptation in African Indigenous Chickens | [DOI](https://doi.org/10.1093/molbev/msab156) · [原版 PDF](pdf/gheyas_african_chickens.pdf) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) | 环境变量贡献、ENM、RDA 三序图、FST/XP-EHH |
| Groza (2024). A unified framework to analyze transposable element insertion polymorphisms using graph genomes | [DOI](https://doi.org/10.1038/s41467-024-53294-2) · [原版 PDF](pdf/groza_graffite.pdf) · [CC BY-NC-ND 4.0](https://creativecommons.org/licenses/by-nc-nd/4.0/) | TE 插入多态检测流程 GraffiTE：图泛基因组 + 结构变异检测，TE 基因分型与基因型填充方法参考 |
| Guan (2025). Genetic regulation of gene expression across multiple tissues in chickens | [DOI](https://doi.org/10.1038/s41588-025-02155-9) · [爱丁堡大学馆藏全文](https://www.pure.ed.ac.uk/ws/portalfiles/portal/498382057/ChickenGTEx_MSPT_Clean.pdf) | 鸡多组织 eQTL/调控变异图谱；TE 与基因表达关联的功能解释参考 |
| Ho (2020). Phenotypic plasticity as a long-term memory easing readaptations to ancestral environments | [DOI](https://doi.org/10.1126/sciadv.aba3388) · [原版 PDF](pdf/ho_plasticity_reciprocal_transfer.pdf) · [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/) | 表型可塑性与高海拔往返适应；藏鸡与低地鸡互移实验的多组织转录组 |
| Jing-Wei (2026). 地方鸡品种环境适应性的遗传基础 | [DOI](https://doi.org/10.24272/j.issn.2095-8137.2025.592) · [原版 PDF](pdf/yuan_indigenous_chicken_adaptation.pdf) · [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/) | 环境变量筛选、生态位、RDA/LFMM、景观基因组学方法参考 |
| Kim (2020). The mosaic genome of indigenous African cattle as a unique genetic resource for African pastoralism | [DOI](https://doi.org/10.1038/s41588-020-0694-2) | 家畜混合来源与群体历史；地方品种作为独特遗传资源的论证框架 |
| Li (2019). Population genomics identifies patterns of genetic diversity and selection in chicken | [DOI](https://doi.org/10.1186/s12864-019-5622-4) · [原版 PDF](pdf/li_chicken_diversity_selection.pdf) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) | 【藏鸡专用】地方鸡群体结构、遗传多样性与选择模式；样本背景与选择检验参照 |
| Ma (2026). Population genomics reveals association of transposable elements variants with climatic adaptation in wild Amur grape | [DOI](https://doi.org/10.1038/s41467-026-70026-w) · [原版 PDF](pdf/ma_amur_grape_te_climate.pdf) · [CC BY-NC-ND 4.0](https://creativecommons.org/licenses/by-nc-nd/4.0/) | TE 变异与气候因子关联的统计框架；图泛基因组构建流程 |
| Pan (2023). An atlas of regulatory elements in chicken: A resource for chicken genetics and genomics | [DOI](https://doi.org/10.1126/sciadv.ade1204) · [原版 PDF](pdf/pan_chicken_regulatory_atlas.pdf) · [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/) | 鸡调控元件（增强子/启动子）图谱；TE 衍生调控元件的注释资源 |
| Qian (2025). Pangenome analysis of transposable element insertion polymorphisms reveals features underlying cold tolerance in rice | [DOI](https://doi.org/10.1038/s41467-025-62887-4) · [原版 PDF](pdf/qian_rice_cold_tolerance.pdf) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) | 泛基因组图 + TE 插入多态与冷耐受关联；作物中 TE-环境适应的分析范式 |
| Sasaki (2026). Transposable elements: Drivers of regulatory innovation and adaptation in plants | [DOI](https://doi.org/10.1016/j.pbi.2026.102982) · [原版 PDF](pdf/sasaki_te_regulatory_review.pdf) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) | 植物 TE 调控机制综述、泛基因组与结构变异；鸡中机制仍需验证 |
| Wang (2015). Genomic Analyses Reveal Potential Independent Adaptation to High Altitude in Tibetan Chickens | [DOI](https://doi.org/10.1093/molbev/msv071) | 【藏鸡专用】藏鸡独立高海拔适应的群体基因组证据；选择信号与群体分化分析 |
| Wang (2020). Author Correction: 863 genomes reveal the origin and domestication of chicken | [DOI](https://doi.org/10.1038/s41422-020-0380-z) · [加州大学馆藏](https://escholarship.org/uc/item/1nz5t6d9) | 更正 Fig. 2 中西亚/南亚颜色标签；不改变样本或结论 |
| Wu (2026). Polymorphic STRs represent unique genetic signals beyond SNPs associated with climate adaptation in
                    Marchantia polymorpha | [DOI](https://doi.org/10.1002/imo2.70134) · [原版 PDF](pdf/wu_str_climate.pdf) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) | 地钱 STR 与 SNP 的互补信息和局部 LD；不是鸡 TE 独立效应的直接证据 |
| Zhang (2016). Genome Resequencing Identifies Unique Adaptations of Tibetan Chickens to Hypoxia and High-Dose Ultraviolet Radiation in High-Altitude Environments | [DOI](https://doi.org/10.1093/gbe/evw032) · [原版 PDF](pdf/zhang_tibetan_chicken_hypoxia_uv.pdf) · [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/) | 【藏鸡专用】高原低氧与强紫外适应的重测序证据；藏鸡与低地鸡的比较框架 |

## 样本来源复核用的补充材料

- [Wang et al. 2020 补充方法与图表（PDF）](https://pmc.ncbi.nlm.nih.gov/articles/instance/7395088/bin/41422_2020_349_MOESM1_ESM.pdf) · [原论文 DOI](https://doi.org/10.1038/s41422-020-0349-y)
- [Wang et al. 2020 补充表 S1（Excel）](https://pmc.ncbi.nlm.nih.gov/articles/instance/7395088/bin/41422_2020_349_MOESM2_ESM.xlsx) · [原论文 DOI](https://doi.org/10.1038/s41422-020-0349-y)

## 基因型填充、PC 与 K 参数选择方法学参考（2026-12-02）

| 文献 | DOI / 许可及全文状态 | 用途 |
| --- | --- | --- |
| Frichot (2015). LEA: An R package for landscape and ecological association studies | [DOI](https://doi.org/10.1111/2041-210X.12382) · 公开转载许可待核实；保留 DOI，不公开上传该 PDF。 | PCA、sNMF、潜在因子 K 的选择及原始统计量校准；注意文献使用 LFMM 第一代实现。 |
| Chen (2021). Investigating the Effect of Imputed Structural Variants from Whole-Genome Sequence on Genome-Wide Association and Genomic Prediction in Dairy Cattle | [DOI](https://doi.org/10.3390/ani11020541) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) · [原版 PDF](pdf/chen_2021.pdf) | SNP 辅助 SV 填充、交叉验证及填充准确率分层；为未来方法比较提供参考。 |
| Yang (2026). Pangenome-based structural variant imputation enables large-scale genotype-phenotype studies in dairy cattle | [DOI](https://doi.org/10.1038/s41467-026-75219-x) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) · [原版 PDF](pdf/yang_2026.pdf) | SV 自填充与 SNP 辅助 SV 填充、Beagle、人工遮蔽验证、按 SV 类型与群体分层；本轮自填充重点参考。 |
| Caye (2019). LFMM 2 | [已存原版 PDF](pdf/caye_lfmm2.pdf) · [DOI](https://doi.org/10.1093/molbev/msz008) | LFMM2 方法及参数选择；与本次上传的同 DOI 文献去重。 |

Chen 2021 和 Yang 2026 保存为原版 PDF。Caye 2019 沿用已存 PDF，Frichot 和 François 2015 保留出版社全文入口。
