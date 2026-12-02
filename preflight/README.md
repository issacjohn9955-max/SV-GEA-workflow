> 当前正式输入已冻结为[1505只最终面板](../final_panel/README.md)。本页的1484只、79195位点及既有结果属于历史版本。

# 全面板核对与本地分析输入组装

2026-12-02 将 31 个后补独立 call 的核对范围从第 1 号染色体 10 Mb 扩展到整个 SV 面板。联合 VCF 的 1,503 个样本列与审核表一致。31 个后补文件各有 79,200 条记录，位点顺序与 `CHROM, POS, ID` 唯一键一致。逐字段比较 `CHROM, POS, END, ID, REF, ALT` 后，共有 5 条记录在至少一个后补文件的 ALT 表示上不同。保守使用 **79,195 条严格共有记录**，完整保留主分析队列的 1,484 只及 81 个环境组。此次更新未新增个体剔除；46 只待细化地理记录的个体和 4 只属于两个小样本组的个体沿用原有审核决定。

[面板核对摘要](results/full_panel_site_audit.json)保存逐文件匹配统计。该摘要使用与试跑一致的替代 ID。完整位点差异、原始编号映射、BCF 和源 VCF 保存在本地。原始分型数据与元数据仍由已有审核版本管理。

## 全面板核对

输入为冻结的保留个体 TSV、已索引的选定联合 VCF，以及 TSV 中 `vcf` 列记录的独立 call 文件。迁移到其他服务器时，将这些路径改为该服务器实际位置。底层依赖为 Python 3.10+ 和 bcftools。每个文件通过位点哈希独立验收，未受影响的文件可从校验记录续跑。

```bash
bash preflight/start.sh runs/panel_preflight \
  --metadata /path/to/retained1534.with_quality_geography.tsv \
  --joint /path/to/SV_1503.user_selected.full.vcf.gz

bash preflight/status.sh runs/panel_preflight
```

`panel_check.json`记录已核对的样本头、记录数、差异类型和共有行数。成功时还会写出 `strict_common_site_rows.txt` 和 `discordant_site_keys.tsv`。它们的行号以该次核对的联合 VCF 为准。坐标、ID 或顺序对不齐时，预检报错并保留诊断，组装步骤要求预检通过。

## 组装本地全范围 BCF

使用同一轮审核的本地 `sample_id_key_and_disposition.tsv` 和冻结样本、环境组表。文件里每个替代样本必须和环境组逐一匹配。示例将 10 Mb 试跑所用的队列扩展至严格共有全范围位点。这一步生成 GT-only BCF 和索引，用于后续正式建模。

```bash
SV_PANEL_TASK=assemble bash preflight/start.sh runs/panel_inputs \
  --metadata /path/to/retained1534.with_quality_geography.tsv \
  --joint /path/to/SV_1503.user_selected.full.vcf.gz \
  --preflight runs/panel_preflight \
  --key /path/to/sample_id_key_and_disposition.tsv \
  --samples pilot/samples.tsv --groups pilot/groups.tsv \
  --config-template configs/run.template.json

bash preflight/status.sh runs/panel_inputs
```

写出的 BCF 会重新读取，检查样本顺序并逐位点、逐个体核对 GT 流。通过后目录内包含 `strict_common.gt.bcf`、`strict_common.gt.bcf.csi`、`samples.tsv`、`groups.tsv`、`run.json` 和 `assembly_report.json`。5 条 ALT 表示有差异的位点从分析输入中统一排除，保留记录中的 GT 沿用实测编码。表型采用已经冻结的 81 个区域环境代理组。

[组装验收记录](results/full_panel_assembly_receipt.json)保存输出文件的 SHA-256。此次回读校验覆盖了 117,525,380 个 GT 字段（含原有缺失）。抽取第 1 号染色体 1–10,000,000 bp 后，1,452 条位点的六字段键、有序 GT 及样本顺序均与公开试跑 BCF 一致。全范围关联模型尚未启动。

## English

The full-panel check compares sample headers and the ordered `CHROM, POS, END, ID, REF, ALT` fields for all joint and supplementary calls. All sample headers and site identities align. Five of 79,200 records have differing ALT representations in at least one supplementary file. The assembly workflow uses the 79,195 strictly matching records for the same 1,484-sample cohort. It writes and verifies a local GT-only BCF, its index, and the aligned analysis inputs.

The [assembly receipt](results/full_panel_assembly_receipt.json) records 117,525,380 verified GT fields, including existing missing codes. The chromosome 1 pilot slice exactly reproduces the 1,452 public pilot records, their ordered calls, and the sample header. Genome-wide association has not run.
