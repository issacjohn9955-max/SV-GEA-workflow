> 当前正式输入已冻结为[1505只最终面板](../final_panel/README.md)。本页的1484只、79195位点及既有结果属于历史版本。

# 全 SV 面板运行与诊断

## 先验收输入

按[全面板预检与组装说明](../preflight/README.md)写出 BCF、样本表、环境组表与 `run.json`。使用新输出目录运行准备阶段。源 BCF、环境表、配置或代码发生变动时，使用新目录保留各版本的输入指纹和结果。

```bash
SV_PREPARE_ONLY=1 bash start.sh runs/panel_inputs/run.json runs/panel_analysis
bash status.sh runs/panel_analysis
```

准备阶段验证样本和环境组匹配，并在读分型前检查气候及已启用的地理变量是否有常数列、线性依赖。若启用区块置换，检查区块至少允许 19 个非恒等置换。PCA 后对 PC 3、5、10 的联合设计再次检查。以下文件都在 `prepared/` 下，并随阶段检查点校验。

`worker.log` 记录分型读取、PCA 和频率计算、矩阵写入以及 Gram 计算的时间。准备阶段使用低压缩级别写出标准 gzip TSV，以减少大型矩阵的写入时间。Python 和 R 的读取命令照常使用。

| 文件 | 检查内容 |
| --- | --- |
| `environment_correlations.tsv` | 环境组等权的气候变量 Pearson 相关矩阵 |
| `environment_vif.tsv` | 每项环境、地理和 PC 预测变量的 VIF，分别按环境组和个体计算 |
| `environment_design.tsv` | 样本量、设计秩、最大 VIF、奇异值比以及残差自由度。个体层自由度预先扣除指定的 LFMM2 潜在维数 |
| `marker_catalog.tsv.gz` | 每个 ALT 的可判读个体数、可估计频率的环境组数和各方法的入模资格 |
| `settings.json` | 实际的个体数、环境组数和进入 PCA、RDA、LFMM2 的等位列数 |

VIF 衡量一个预测变量在其余变量条件下的方差膨胀。若 VIF 较高，可用相关矩阵定位冗余来源，再结合生态假设和变量定义决定是否拆分模型或调整环境变量。这里的 VIF 对应显式预测项，LFMM2 拟合潜在因子后的设计仍由 R 检查；个体层诊断按个体重复环境值，组层表每环境组只出现一次。

位点目录中 `called_individuals` 仅计入可从完整 GT 得到剂量的个体。 `usable_environment_groups` 仅计入达到当前 `min_called_per_group` 的组。LFMM2 使用完整且可变的个体剂量列。RDA 使用各环境组均有可估频率且频率有变异的列。三种方法可能使用不同位点集合，解释候选重叠时应先查各自的检验分母。

## 继续建模

用相同配置、相同输出目录继续，准备结果通过指纹和内容校验后会被复用。可选 `SV_RENDER_FIGURES=1` 在统计阶段结束后渲染图件。

```bash
bash start.sh runs/panel_inputs/run.json runs/panel_analysis
bash status.sh runs/panel_analysis
```

正式模板的 RDA 按输入表的 `block` 限制置换。更换区块方案或环境变量时，请在配置及环境表中记录选择，并另建输出目录。三套 PC 使用同一置换种子。

## LFMM2 两种求解器

旧配置省略 `lfmm_solver` 时，直接由 `LEA::lfmm2` 拟合潜在因子。正式模板使用 `"lfmm_solver": "gram"`。两条路径都对同一观测数据建模，在同一联合设计中使用同一 K、岭参数、效应检验、基因组控制与 BH 校正。

记中心化后的剂量矩阵为 `Yc`，中心化显式设计的完整左奇异基为 `Q`，LFMM2 的岭权重对角阵为 `D`。直接 SVD 作用于 `D Qᵀ Yc`。Gram 实现先保存 `G = Yc Ycᵀ`，再对 `D Qᵀ G Q D` 做对称特征分解。其前 K 个特征向量与特征值平方根给出相同的左奇异子空间，再按 LFMM2 的变换返回个体潜在因子。因子符号和基底可随数值算法变化，关联回归使用的是其列空间。若 K 恰好切在数值上无法区分的特征值之间，Gram 实现会提示复核 K 或改用 LEA。三个 PC 规格可共用一份 G，特征分解的维度由个体数决定。

在两个仅求解器不同的试跑上，可以对照 PC3、PC5、PC10 的逐位点效应、P、q、诊断表和候选表。

```bash
python3 tests/verify_lfmm_solvers.py runs/pilot_lea runs/pilot_gram
```

## 本次实测验证

- 10 Mb 试跑的 12 个统计阶段通过参考结果对照，并重新生成了 17 张图。两种 LFMM2 求解器的 PC3、PC5、PC10 候选表一致，逐位点 q 值最大绝对差异约为 `6.03e-11`。
- 全范围 BCF 的 79,195 条记录中，37 条没有 ALT，1 条有两个 ALT，共展开为 79,159 个 ALT 列。按本次队列和阈值，78,332 列用于 PCA，49,889 列通过 LFMM2 的输入筛选，72,591 列通过 RDA 的输入筛选。
- 按全范围 SV 计算 PC 后，三套联合设计均满秩。PC10 下经度的 VIF 为组层 9.57、个体层 10.26，提示比较 PC3、PC5 和 PC10 时同时查看地理项的共线性。这些数值是准备阶段的诊断。
