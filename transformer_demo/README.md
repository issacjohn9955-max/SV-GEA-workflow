# ChickenSV-Transformer v0.1

基于真实鸡结构变异的自监督 Transformer 研发与本科科研教学 Demo。主研究问题是能否用邻域基因型恢复已知 GT，以及准确率与非参考一致率约束下能接纳多少预测。

## 阅读和复现

- [中文科研与教学 PDF](ChickenSV_Transformer_Demo_Report_CN.pdf) · [可编辑 Markdown](reports/ChickenSV_Transformer_Demo_Report_CN.md)
- [Figure Gallery](reports/FIGURE_GALLERY.md) · [模型代码](src/models/encoder.py) · [配置](configs/demo.json)
- [阶段报告](reports/) · [训练日志](logs/) · [真实统计](results/) · [参考文献](references/)
- [检查点及 SHA-256](checkpoints/README.md) · [输入数据与分割校验](data_manifests/README.md) · [公开工件校验](SHA256SUMS)

| 结果 | 数据文件 |
|---|---|
| 数据审核与真实分母 | [全队列和 Demo 审核](results/data_audit.json) |
| 基因型恢复 | [主分割](results/main_metrics.tsv) · [空间折](results/fold0_metrics.tsv) · [分层](results/main_strata.tsv) |
| 选择性接纳 | [阈值和测试接纳](results/main_thresholds.tsv) · [区间](results/main_bootstrap.tsv) |
| 表征与技术缺失 | [诊断](results/representation_diagnostics.tsv) · [Attention 与 LD](results/attention_correlations.tsv) |
| 空间迁移 | [84 组 OOF 指标](results/environment_oof_metrics.tsv) · [各折审计](results/environment_fold_audit.tsv) |

在核实的非 Master Linux 研发机执行。使用 [environment.yml](environment.yml) 定义的 Conda 环境、可用的 CJK 字体（推荐 Noto Sans/Serif CJK SC）、Pango、Pandoc 和 Poppler。已安装依赖时可以直接选择对应 Python。依赖用独立目录安装。

```bash
conda env create -f environment.yml
conda activate chickensv-transformer
export CHICKENSV_PYTHON="$(command -v python)"
BASE_PYTHON="$CHICKENSV_PYTHON" bash scripts/install_cpu.sh
bash scripts/install_report.sh
export CHICKENSV_DEV_HOST="$(hostname -s)"   # 先独立核实此节点为研发机
export CHICKENSV_PANEL=/absolute/path/to/frozen/final_panel
export CHICKENSV_ENV35=/absolute/path/to/data/environment
export CHICKENSV_CATEGORIES=/absolute/path/to/individual_classification.tsv
bash scripts/run_demo.sh
bash scripts/status.sh
```

已有工件时可分步执行 `bash scripts/prepare.sh`、`bash scripts/train_models.sh`、`bash scripts/evaluate.sh`、`bash scripts/render_figures.sh` 或 `bash scripts/build_report.sh`。长时间执行的训练与评估建议走一键入口，后台由 setsid/nohup 托管，tmux 只读查看。训练从已保存的完整 epoch 恢复。可单独执行任意图，例如 `python figures/fig_t3/plot.py`，无需原始基因型或模型权重。图和 PDF 可从发布分支公开统计重建。CPU 单元测试使用 `source scripts/runtime.sh; "$PY" -m unittest discover -s tests`。

主要数据入口、个体坐标、真实原始 GT、逐个体表征、预测矩阵、OOF 逐组残差和恢复用 AdamW 检查点留在服务器的受限 `private/` 或 `checkpoints/` 目录。公开内容包括验证选中的小型权重、逐轮训练日志、统计和公开绘图数据。结果只属于本 Demo。
