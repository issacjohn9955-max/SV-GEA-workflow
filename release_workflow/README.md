# 跨服务器部署及运行

发布快照为 **`workflow-exploratory-production-v1`**。主配置为 [config.json](config.json)。默认在 pilot 模式执行单阶段。**正式运行在目标服务器明确授权后进入 exploratory production。** 产出以探索性命名，正式确认性结论另行校准及验证。当前开发服务器由机器标识哈希锁定，实际 production 在该服务器一律拒绝。

## 1. 获取固定版本与软件

```bash
git clone https://github.com/issacjohn9955-max/SV-GEA-workflow.git
cd SV-GEA-workflow
git switch --detach origin/workflow-exploratory-production-v1
mamba env create -f release_workflow/environment.yml
conda activate sv-gea-release
```

环境文件固定兼容发行系列。本轮服务器逐包实测版本在 [preflight 记录](../docs/release_pc5_k10/preflight.json)，与环境文件的次版本解算分别报告。Linux 需要 Python、Rscript（vegan/permute）、Pillow、NumPy、SciPy、pandas、Matplotlib、scikit-learn；BCF 恢复或原始记录核验使用 bcftools。已有 R 库可保留，用 `R_LIBS` 指定，`--rscript` 可指定程序路径。tmux 和 GNU time/timeout 用于后台运行及进度。环境数据随代码保留，WorldClim 栅格可选，仅在重新提取时需要。

## 2. 输入布局及迁移

[inputs.json](inputs.json) 逐文件列出来源、目标相对路径、字节数、SHA-256 和必要性。按其中 `root=data` 的条目将冻结 BCF/CSI、call 数组、原始 ALT 目录、样本和组设计、PCA 结构标记表准备到 `DATA` 根目录。环境默认随仓库的 `docs/multi_environment/data/environment/`，可用 `--environment` 指定异路径的完全相同版本。不要转移原始序列、私有身份映射或历史会话目录。大文件不需要上传 GitHub。

推荐用 `rsync --partial --append-verify` 在授权的两台服务器之间传输已有输入，每个文件写到清单中的目标相对路径。BCF 分卷也可从仓库在 `final_panel_imputed_v1` 重建，运行 `python scripts/restore_panel_data.py final_panel_imputed_v1`，随后将 BCF 和 CSI 移到 `DATA/panel/`。数组可通过上一版 [locus preparation](../docs/locus_inference/) 的原始审计及选择性填充 sidecar 重建。部署以迁移已冻结、经校验的版本为默认。约 0.8 GiB 的输入中，剂量、等位基因数、倍性和结构标记文件仅需复制一次。预检会验证实际文件内容，不能以文件名代替 SHA-256。

```bash
DATA=/path/to/sv-gea-data
OUT=/path/to/sv-gea-release
python release_workflow/main.py preflight --data-root "$DATA" --out "$OUT" --mode production
python release_workflow/main.py gea --data-root "$DATA" --out "$OUT" --mode production --dry-run
```

两条命令均为只读。报告 CPU 配额、可用内存、输出盘余量、软件版本、主配置/输入清单哈希及目标机器哈希。使用另一输出目录运行 smoke test，避免和正式状态共用路径。

```bash
SMOKE=/path/to/sv-gea-smoke
python release_workflow/main.py prepare --data-root "$DATA" --out "$SMOKE" --mode pilot
bash release_workflow/launch.sh gea --data-root "$DATA" --out "$SMOKE" --mode pilot \
  --chromosomes 5 --environments bio3 bio15 --workers 2
bash release_workflow/status.sh "$SMOKE/gea"
```

## 3. 由所有者授权后启动完整 35 环境

由项目所有者在目标服务器核对预检报告后，另存 [授权模板](authorization.template.json)。将状态填为 `owner_authorized_exploratory`，记录 `authorized_by`，并填写预检输出的 `host_sha256`、`identity.config_sha256` 和 `identity.inputs` 到对应字段。将授权文件保存在 Git 之外。进入正式运行需同时传 `--mode production`、`--authorize-production`、`--receipt`。原开发机、主配置漂移、错误的机器哈希或输入不符均会被拒绝。

```bash
AUTH=/private/owner-authorization.json
COMMON=(--mode production --authorize-production --receipt "$AUTH" --data-root "$DATA" --out "$OUT")
bash release_workflow/launch.sh prepare "${COMMON[@]}"
bash release_workflow/status.sh "$OUT/prepare"
# prepare/complete.json 出现后，再启动 GEA。
bash release_workflow/launch.sh gea "${COMMON[@]}" --workers 8 --memory-gib 40
bash release_workflow/status.sh "$OUT/gea"
# gea/complete.json 出现后，再汇总。
bash release_workflow/launch.sh evidence "${COMMON[@]}"
# evidence/complete.json 出现后，再绘图。
bash release_workflow/launch.sh figures "${COMMON[@]}"
```

生产 GEA 固定全常染色体和 35 项边际分析，不能用范围参数缩成未披露的正式分析。阶段默认输出到 `OUT/<stage>/`。运行器按染色体动态排队，每个染色体–环境为一个检查点，固定 BLAS 单线程。并行度按可用 CPU、配置上限和内存预算取较小值，可用 `--workers`、`--memory-gib` 调整。预测需独立启动。生产实测硬件、统计证据和环境性能须在目标服务器确认。

中断后保留输出目录，重新执行原命令。已经通过自身 SHA-256 校验的染色体–环境分片跳过，未完成/损坏分片重新计算。可根据站点规则用 PID 或调度系统停止自己启动的进程。启动器采用 setsid/nohup，tmux 只显示进度；故障自动重试 3 次、间隔 15 秒、每次上限 3 小时。若目标机器单阶段明显超出该窗口，持续重跑会沿已完成分片继续。单环境错误记录在 `incomplete.json` 或对应染色体的 `last_attempt.json`，其余任务可继续。结合 `worker.log` 定位原因，输入更换需要新的结果根目录。

## 4. 可选阶段

| Stage | 命令及产物 |
|---|---|
| 0 | `preflight` 与 `--dry-run` 核对数据、配置、环境和授权 |
| 1 | `prepare` 建立全部 ALT 资格表及 LOCO Gram 缓存 |
| 2 | `gea` 执行每环境的个体 OLS/CR2/HAC、组 GLS 与偏秩。GC 在环境家族合并时计算 |
| 3 | `sensitivity ... --loci candidate_ids.txt --environments bio3 bio15`，一行一个 ALT。PC10/K10、PC5/K8、PC5/K20。IPW、MNAR 和亚群支持可用既有诊断与审核文件另行追加 |
| 4 | `multivariate ... --chromosomes 1 5 10 22`，九变量条件 GLS 与 34 区块限制下的偏 RDA。可指定其他常染色体。RDA 使用完整、变异的组响应，固定上限 1,200 个 ALT |
| 5 | `evidence ... --sensitivity-stage sensitivity` 可附已存在的敏感性阶段，生成方法分区统计、全 ALT 目录、分母、候选及注释接口 |
| 6 | `prediction ... --environments bio1 bio15 wind_coldest`，34 区块外层、内层调参，默认 Chr1 前 10 Mb、配置指定的代表性环境目标。指定其他区域时作为独立运行 |
| 7 | `figures ... --focus-locus ALT_ID --focus-environment bio3`，读取结果而无需重算关联。各 Figure 独立目录，产出 PDF、SVG、PNG、图件清单和真实频率/LD/模型数据 |

如需在同一输出根目录另开有限范围的敏感性、预测或图件，使用不同的 `--stage-name`。图件和证据分别可用 `--evidence-stage` 与 `--gea-stage` 指向匹配输入阶段。运行时不要并行写同一阶段目录。当主结果完成后运行图件；RDA 和 Fig. 5 未执行时有明确占位。随后可追加独立群体、独立读段/分型或实验验证；同队列模型 concordance 和功能邻近证据单独记录。

证据阶段的 `results/` 按方法/PC/K 分片，包含效应、SE、CI、原 P、逐环境 BH、整体 BH/BY、类别分层 Holm、有效组数/区块数与状态。`alt_inventory.tsv.gz` 保留 79,173 个 ALT、原始 ID/坐标/完整 REF/ALT、科学资格与缺失/填充值说明。未计算的家族成员以隐式 P=1 参与调整。未进入运行家族的 ALT 按目录与原因保留。家族内未产出统计的组合在 `untested_pairs.tsv.gz` 标记覆盖或拟合失败范围。探索性候选输出与校准审核、独立验证等级分离。
