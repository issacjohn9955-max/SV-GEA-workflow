# SV–环境扩展算法

当前主流程包含偏秩相关、联合 LFMM2、偏 RDA、空间嵌套核岭回归及 PCA 3/5/10。运行以下入口可在已完成的同一队列、同一位点和同一环境表上增加敏感性及机器学习验证。

```bash
bash extended/start.sh runs/extended_pc3 final_panel_pilot/results --pc 3 --k 3 5 10 --forest
bash status.sh runs/extended_pc3
```

支持 `--pc 3`、`5` 或 `10`。为不同规格分别指定输出目录。`--forest` 可独立关闭。运行通过已校验的主流程检查点读入配对数据。后台任务用 setsid/nohup，tmux 作监视看板，每次限 6 小时、最多重试 3 次。完成结果按阶段保存文件大小、SHA-256 和父阶段指纹。

| 分析 | 说明 | 主要输出 |
| --- | --- | --- |
| LFMM2 单环境与联合 | 每个环境在主 K 上单独拟合，保留同一批个体、ALT 列和显式 PC、地理协变量。联合模型用 K 网格 | `lfmm_pc*`、`lfmm_paired/<environment>.tsv.gz` |
| 偏秩敏感性 | 无校正、仅 PC、常染色体检验家族。对主模型显著对进行固定 PC 的留一代理组诊断，每环境最多十对 | `association_sensitivity/partial_sensitivity.tsv.gz`、`leave_one_group.tsv` |
| 偏 RDA 门控 | 沿用主模型的整体和轴门控。在合格轴上试 3、3.5、4 SD 载荷阈值 | `rda_thresholds.tsv` |
| 跨方法证据 | 同一 ALT、同一环境匹配偏相关和 LFMM2；RDA 在 ALT 层记录探索性支持。严格交集另外要求同方向 | `candidate_evidence.tsv`、`evidence_counts.tsv` |
| 空间随机森林 | 34 区块外层留出，内层按训练区块选择叶节点大小和分裂特征比例。以训练组方差选至多 200 个 SV 特征 | `random_forest/predictions.tsv`、`metrics.tsv` |

联合模型效应是控制其他环境后的条件效应，单环境拟合与 K 的变化还会改变潜在结构。每个模型 BH 在该环境的可检验 ALT 中计算。偏 RDA 的载荷筛选是探索性阈值。跨方法一致性用于候选排序；区块外气候预测用于评估泛化。SV 主线只使用 SV 基因型。需要解读的外部数据（例如 SNP、表型或功能注释）应先独立完成匹配。

The extended branch adds matched univariate/joint LFMM2, K sensitivity, rank/RDA sensitivity, multi-method candidate alignment, and a grouped nonlinear prediction benchmark.
