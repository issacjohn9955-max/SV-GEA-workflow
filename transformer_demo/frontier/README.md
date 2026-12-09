# ChickenSV-Transformer · 容量和 SV-GEA 验证

[中文报告](ChickenSV_Transformer_Feasibility_CN.pdf) · [可编辑稿](reports/frontier_CN.md) · [真实试验统计](results/) · [容量图](figures/capacity/) · [空间验证图](figures/spatial/) · [权重](checkpoints/) · [文件校验](SHA256SUMS)

本模块在验证过的非 Master 工作站运行。交叉拟合局部 LD 特征、三档宽度及三个训练预算使用相同训练个体和验证遮蔽。复用原主测试，再用重新训练的独立空间折对比供体法。两次 LOCO 小实验均排除 Chr22，使用实际基因型与明确标注的合成环境、已知效应，以检验校正后误报和功效。

依赖与观察面板按上级 README 准备。上一版供体概率可从既有验证流程重建。项目根目录运行 `bash frontier/run.sh`，进度 `bash frontier/status.sh`。同一工作站的 CPU 调度共给三档配置 66 个逻辑线程。已存在检查点可按轮次续跑。额外的 Transformer/CNN 与半量/全量对照用 `bash frontier/architecture.sh`；完成后用 `bash frontier/build_report.sh` 重建含中文模型架构教程的报告。

结果适用范围见报告。代码及统计与正式 PC5/LFMM2 K10 生产工作流独立。实验验证完成前未安排英伟达租赁或 CUDA 工作流。
