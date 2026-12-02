# 环境、个体与 SV 分型核对

当前面板冻结 1,505 只、84 个环境组、34 个空间区块。分型审核通过的登记样本为 1,523 只，其中 5 只缺少获准的环境点，13 只所在组低于共同分析的入组标准。

| 需要查看的内容 | 文件 |
| --- | --- |
| 1,523 只逐只登记标签、审核决定、环境归组 | [逐只审核总表](../final_panel_pilot/environment_audit/retained_sample_alignment.tsv) |
| 1,505 只的实际环境输入 | [个体环境](../final_panel/environment.tsv) · [样本组映射](../final_panel/samples.tsv) · [环境组](../final_panel/groups.tsv) |
| 地点证据、地理精度和数据来源 | [逐个体环境证据](../final_panel/environment_provenance.tsv) |
| 独立检查结果 | [全范围一致性](final_panel_alignment.json) · [试跑一致性](pilot_alignment.json) · [源 GT 校验](../final_panel/genotype_validation.json) · [栅格重提](../final_panel/climate_validation.json) |
| 分型复原、冻结与核验 | [全范围输入与分片](../final_panel/README.md) · [输入哈希](../final_panel/manifest.json) · [10 Mb 输入](../final_panel_pilot/README.md) |

```bash
python3 tests/check_split_storage.py final_panel
python3 tests/verify_final_panel.py final_panel/run.json
python3 tests/verify_final_panel.py final_panel_pilot/run.json
```

校验先验证冻结的模型输入字节数与 SHA-256，并核对替代 ID 的唯一性、BCF 样本顺序、组与区块一致性、7,525 个气候值和 3,010 个坐标值。以 1,523 只的经审核登记表确认最终名单及 18 只未入组原因。环境值表示区域代理的常年气候。地理证据的精度与环境数值的正确性分别记录。

The two receipts verify the BCF sample order, the sample-to-group join, climate and coordinate values, and the public provenance records used by the current cohort.
