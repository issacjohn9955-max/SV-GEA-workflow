# ChickenSV-Transformer · 局部 LD 优化

[中文报告](ChickenSV_Transformer_Optimization_CN.pdf) · [可编辑文稿](reports/optimization_CN.md) · [科研图](figures/optimization/) · [统计表](results/) · [权重](checkpoints/)

固定 256-SV 窗口、1,176 只训练鸡、共同遮蔽集和各 1,620 次优化更新，比较两种容量。局部 LD 证据按训练个体亲缘分量跨折估计。独立评估同时比较同条件局部供体、仅条件 LD、原 256-SV 模型和验证拟合的供体混合。所有结果都是配对真值遮蔽试验。

安装上一级 Demo 所需的 PyTorch、NumPy 等包。需要父目录已有冻结面板及可复现的 scaling 实验基线。在本项目根目录执行 `bash optimize/run.sh`，用 `bash optimize/status.sh` 查看进度或打开只读 tmux 看板。全流程分配工作站的 66 个逻辑 CPU，使用验证损失选择检查点。使用 `bash optimize/build_report.sh` 可从现存统计重建图和 PDF。公开校验见 [SHA256SUMS](SHA256SUMS)。
