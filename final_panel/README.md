# 最终面板：1505只，2026-12-02冻结

这是后续正式分析的唯一最终样本面板：**1505只、84个环境组、34个5°空间区块、79,200条完整SV图记录**。此前QC保留1523只，其中环境未定位5只及环境组少于3只的13只不进入本最终面板。它们的原始分型仍保留在本地QC归档。本轮没有新增基因型质量过滤、缺失填充或位点过滤。

## 输入与运行

`genotypes.gt.bcf` 和 `.csi` 是全基因组GT输入；`samples.tsv` 的样本顺序严格等于BCF列顺序；`groups.tsv` 为84组模型环境输入；`environment.tsv` 给出1505只逐个体的完整环境对照。P编号沿用2026-12-02 QC1523视图，保留编号空档，不再随排序重编号。真实ID映射、带DP/GQ等FORMAT的完整VCF及其索引保存在本地最终面板目录。

```bash
python3 tests/verify_final_panel.py final_panel/run.json
SV_PREPARE_ONLY=1 bash start_final.sh runs/final1505
bash start_final.sh runs/final1505
```

`manifest.json` 冻结BCF、索引、样本表、环境表、环境证据及配置的字节数和SHA-256。正式配置启用`panel_lock`，准备和调度阶段都会检查输入；文件被改动或配置指向旧文件时拒绝运行。修订应创建新面板版本，禁止覆盖本冻结目录。各方法的逐位点可估性仍由既有阈值判断，不改变这1505只固定名单。

## 环境清洗与精度

五项变量为`bio3,bio15,bio18,wind,srad`，来源WorldClim 2.1、1970–2000常年值、5弧分栅格。[变量和单位](environment_dictionary.tsv)记录风速12月均值与辐射换算`/86.4`。所有1505只五项环境完整、有限，84个坐标点全部通过独立栅格重提核验，容差`1e-4`。环境不按个体分型缺失率填充或修改。

新增区域代理源于用户确认：泰国Chiang Mai7只、斯里兰卡Uva4只、比利时KV相关Limburg区域10只进入最终面板。其余新增代理中的9只因环境组不足3只不入最终模型。比利时仅对Hasselt、Genk、Meeuwen候选局部区域比较，五变量极差/均值均不超过本轮工作性10%标准；不推断比利时全国环境一致，也未证明历史具体采样农场。Uva由用户指定，原文与附表标签冲突保留在来源证据中。

[逐只来源与精度](environment_provenance.tsv)保留地名、代理依据和定位不确定性。区域代表坐标不等于采样GPS；气候表示区域常年环境，不表示圈养鸟舍微环境。气候组等权相关矩阵和VIF保存在诊断表中，未据此自动删变量或改样本。

## 验收与历史

- `genotype_validation.json`：完整79,200条记录、119,196,000个GT字段与最新联合源数据一致，含原始缺失；未以0/0替换缺失。
- `climate_validation.json`：84个点五项环境独立核验。
- `environment_cleaning.json`：清洗规则和数量。
- `environment_group_summary.tsv`、`environment_correlations.tsv`：气候范围与共线性诊断。

31个后补call已完成真实等位映射并纳入同一联合VCF。本最终面板使用全部79,200条合并图记录，旧预检因ALT表示不一致而暂取79,195条的版本已经归档。`pilot/`及`preflight/results/`仍是历史1484只队列的参考结果，不能解释为本最终面板结果；本轮冻结输入，没有重跑全基因组关联模型。
