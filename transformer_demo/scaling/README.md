# ChickenSV-Transformer v0.2 · 联合 scaling

[新版中文报告](ChickenSV_Transformer_Scaling_Report_CN.pdf) · [可编辑源稿](reports/ChickenSV_Transformer_Scaling_Report_CN.md) · [图 S1](figures/joint/) · [图 S2](figures/errors/) · [图 S3](figures/training/) · [配置](configs/joint.json)

这版同时增加 Transformer 参数、同染色体上下文长度和训练个体数。主问题是联合放大是否给同一批遮蔽 GT 带来持续收益。三档共用冻结主测试鸡和原始人工遮蔽位置。新版报告记录同范围供体、NRC、置信度覆盖与资源时间。每档一随机种子，三个设计因子同时变化，结果只估计该扩容路径。

- [统一配对测试统计](results/metrics.tsv) · [验证阈值](results/thresholds.tsv) · [配对区间](results/paired_deltas.tsv) · [分层统计](results/strata.tsv)
- [训练入口](run.sh) · [评估](evaluate.py) · [制图](plot.py) · [状态](status.sh)
- [中档最优权重](checkpoints/medium_best.pt) · [大档最优权重](checkpoints/large_best.pt) · [公开文件校验](SHA256SUMS)

在已确认的非 Master 工作站执行。在上一级 Demo 目录安装原项目依赖，准备冻结面板、原始主模型和 private/main_predictions.npz。原测试回放数据可根据原项目评价脚本重建。运行 `bash scaling/run.sh`。两档模型使用互不重叠的 33 线程亲和性掩码，需匹配本机硬件拓扑。如果换用研发主机，更新主机检查与 CPU 列表。通过 `bash scaling/status.sh` 或只读 tmux 看板追踪。若只复核公开统计或重建报告，执行 `bash scaling/build_report.sh`。逐样本 GT、预测和恢复用 optimizer 检查点保存在研发机。
