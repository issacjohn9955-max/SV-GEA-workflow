# 服务器运行与复现记录

## 运行环境

本轮使用服务器 44 个物理核心、88 个逻辑线程和 251 GiB RAM。检查时 /data/shine_work 可用 135 GiB，所在可读 CPU cgroup 未公布 cpu.max 限制。Java 11、bcftools 1.24、Python 3.14、NumPy 2.5.3、SciPy 1.18.1、R 和 OpenBLAS 用于计算。R 的 LEA、vegan、permute 和 jsonlite 路径可通过 SV_R_LIBRARY 指定。其他科研及桌面任务保持独立。

Chr10 的 Beagle 5.5 同一遮蔽在 2 线程与 6 线程下，引擎用时分别为 84 和 34 秒。随机算法的输出在不同线程数下有可见差别，复现时固定线程及种子。初筛设置 6 个 Java 并发；局部匹配最高 12 个工作进程，每进程使用 1 或 2 个 BLAS 线程。全矩阵特征分解单进程使用 8 个 BLAS 线程。

| 阶段 | 实测墙钟时间 | 峰值 RSS |
| --- | ---: | ---: |
| 逐字段输入审计和 SHA-256 | 4:16 | 735 MiB |
| 全基因组部分填充、BCF 回读与索引 | 3:10 | 2.12 GiB |
| 全基因组 PCA 和剪枝敏感性 | 0:40 | 1.83 GiB |
| 读取派生 BCF 及组层分析输入构建 | 1:24 | 1.31 GiB |
| 全基因组 PC × K 比较和 60 次零假设模拟 | 1:44 | 1.84 GiB |

## 文件与执行

服务器保留实际输入、掩码与预测、Beagle 原输出、独立校准、拟合统计、PCA 载荷、指标、性能日志和校验和。运行目录为 /data/shine_work/51_SV_parameter_freeze_runs，数据目录中的 [SHA-256](data/input_hashes.json) 标识原始联合、QC、冻结、完整 DP/GQ 及参考长度索引。原始私有 ID 映射、近重复样本对、逐细胞质量和不完整的探索性关联输出位于服务器。

1. 运行 [audit.py](../../genotype_imputation/audit.py)，输入冻结 BCF、完整质量 VCF、QC VCF、联合 VCF、私有样本键和参考 FAI。审计按染色体打包原始等位索引和 DP、GQ。
2. 运行 [cohort_diagnostics.py](../../genotype_imputation/cohort_diagnostics.py)。对约 8,000 个染色体分散的常见 SV，计算共同调用的逐样本基因型不一致率。使用训练姿态的可比 GT，选择小于等于 1% 不一致的成对样本构建联合遮蔽。
3. 使用 [run_batch.py](../../genotype_imputation/run_batch.py) 及 [方案](imputation_protocol.md) 运行各染色体验证。工作单包含 job、chrom、model、rate、seed、map-rate、structured 和私有 clusters 文件路径。记录见 [遮蔽情景表](data/imputation_scenarios.tsv)。正式门槛复核使用 genome_validation 批次。
4. [validation_gate.py](../../genotype_imputation/validation_gate.py) 生成准入规则及各染色体的阻断类型，随后 [freeze_panel.py](../../genotype_imputation/freeze_panel.py) 用全观测数据预测自然缺失并进行 BCF 逆映射校验。
5. [structure.py](../../parameter_selection/structure.py) 计算 PCA、标记载荷与剪枝敏感性，[diagnostic_inputs.py](../../parameter_selection/diagnostic_inputs.py) 读取产物并检查 ALT 次序及环境组。
6. [pc_comparison.py](../../parameter_selection/pc_comparison.py) 对组层偏秩和 RDA 进行诊断。[lfmm_diagnostics.py](../../parameter_selection/lfmm_diagnostics.py) 使用 --pc 5 10 --k 5 --reps 15 做 PC 比较，使用 --pc 5 --k 1 2 3 5 8 10 15 20 --subset 8000 --reps 18 进行 K 粗筛，细筛用 --pc 5 --k 12 15 18 20 22 25 30 --subset 20000 --reps 24。联合复核用 --pc 5 10 --k 5 15 18 20 22 25 30 --reps 60，另用 --match-climate-covariance 做气候协方差敏感性。各命令以同一输入目录的位点和样本次序为准。
7. 使用 [solver_check.py](../../parameter_selection/solver_check.py) 在真实标记子集上对照原 LEA，[summarize_joint.py](../../parameter_selection/summarize_joint.py) 记录结论，[render.py](../../figures/supplement/parameter_selection/render.py) 输出论文和投影图件。

启动时用 setsid 和 nohup 脱离会话，由 [retry_logged.sh](../../genotype_imputation/retry_logged.sh) 记录 3 次尝试上限、15 秒间隔和最长 10,800 秒的阶段执行时间。工作单阶段按验证收据复用。tmux 的 sv-parameter-freeze 为只读进度看板。查看状态时将上述运行目录传给 [status.sh](../../genotype_imputation/status.sh)。

## 已核验和待验收

已核验原 BCF SHA 不变、样本顺序、全质量 VCF 逐 GT 一致、批次间种子、同位点联合遮蔽、兼容映射、离散 GT 接纳规则、派生 BCF 逐记录逆映射、PCA 特征方程与载荷、PC5 和 PC10 共同来源、Gram 与 LEA 数值一致，以及独立和联合诊断的标记分母。已有测试和本轮检查的原始日志保留在服务器。科研图件的 PNG/PDF/SVG 进行了实际渲染检查。

天然缺失的真实 GT 无独立测序技术金标准。未找到可靠的测序批次或亲缘谱系，近重复由 GT 筛查而来。没有匹配到可覆盖全部 GRCg7b 常染色体并得到逐标记确认的真实遗传图谱。模拟结果针对给定空间情景。组层部分 RDA 的置换交换性、标记留一染色体对 PC 决策影响、LFMM2 正式误差控制仍需确认。正式基因型/PC/K 联合配置及 Office 交付的验收因 K 的校准阻断而待完成。
