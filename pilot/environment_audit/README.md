# 环境及队列核对结果 · Environment and cohort audit

本目录记录从 **1,757 个原始登记**到 **1,484 个共同试跑样本**的处理。上一轮已排除 223 个，保留 1,534 个。此次确认了其中 1,503 个联合 VCF 样本和 31 个后补 call 的分型身份。1,488 个体有完整的区域代理气候，逐站点重提复核覆盖 83 个代表点。46 个体缺少可用环境取点，4 个体所在两组未达到共同试跑所需的每组至少三只。公开表用替代 ID，可直接与试跑的 BCF、样本表和模型输出联查。原始编号对照表随源台账保存在服务器。

| 文件 | 内容 |
| --- | --- |
| [cohort_summary.json](cohort_summary.json) | 各阶段的分母、排除和暂挂人数 |
| [retained_sample_alignment.tsv](retained_sample_alignment.tsv) | 1,534 个保留个体的分型来源、头部匹配、登记质控、环境归属、坐标组、五项气候值和试跑状态 |
| [environment_groups.tsv](environment_groups.tsv) | 83 个代理点的经纬度、WorldClim 行列索引、气候值、气候对齐个体数与入组个体数 |
| [environment_disposition_counts.tsv](environment_disposition_counts.tsv) | 按环境证据与试跑处理交叉汇总的人数 |
| [pilot_holds.tsv](pilot_holds.tsv) | 50 个未进入共同试跑的个体和逐行原因 |
| [wild_origin_location_audit.tsv](wild_origin_location_audit.tsv) | 47 个原鸡公开采样地核查记录，包括地点线索、精度、证据类别、参考论文及待补问题。46 个为环境暂挂，1 个在上游已排除 |
| [historical_exclusions.tsv](historical_exclusions.tsv) | 此次试跑前的 223 条排除记录，含替代 ID、品种、排除类别及可用的分型质量指标 |
| [historical_exclusion_counts.tsv](historical_exclusion_counts.tsv) | 223 条历史排除记录的各类别合计 |
| [upstream_joint_vcf_validation.json](upstream_joint_vcf_validation.json) | 上游联合 VCF 的全量校验结果 |
| [cohort_audit.json](cohort_audit.json), [climate_check.json](climate_check.json), [window_gt_check.json](window_gt_check.json) | 本次窗口的样本和位点合并、83 点气候重提、源 GT 逐项比较的独立校验 |
| [SHA256SUMS](SHA256SUMS) | 核对表的发布校验和 |

区域代理点的气候值与原始采样位置证据分开审查。五项气候值来自 WorldClim v2.1 的 1970–2000 年 5 弧分栅格。缺少环境证据的个体使用空值保留待补状态。46 个环境暂挂情况为 16 个可定位到次国家地名但待环境取点、5 个存在多个候选县、11 个动物园地点不明、10 个私人收藏场址不明、4 个斯里兰卡证据冲突。 [WorldClim 数据说明](https://www.worldclim.org/data/worldclim21.html)

The audit tables join to the released pilot through replacement sample and group IDs. `GT_call_rate` and `DP_GQ_rate` are the sample-level quality measures from the curated source table. `GT_header_verified` records sample-header agreement. `pilot_status` gives inclusion or hold decisions for the common regional pilot. Climate extraction verifies values at the chosen proxy locations. Location evidence in the wild-origin table supports separate review of each unresolved assignment.

```bash
cd pilot/environment_audit
sha256sum -c SHA256SUMS
```
