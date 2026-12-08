import pandas as pd

from src.common import REPORTS, RESULTS


def rows(frame, fields):
    return "\n".join("| " + " | ".join(str(f(getattr(r,k))) for k,f in fields) + " |" for r in frame.itertuples())


def pct(x):
    return "—" if pd.isna(x) else f"{x:.2%}"


def dec(x):
    return "—" if pd.isna(x) else f"{x:.4f}"


def build_benchmark():
    main = pd.read_csv(RESULTS/"main_metrics.tsv",sep="\t").set_index("model")
    spatial = pd.read_csv(RESULTS/"fold0_metrics.tsv",sep="\t")
    thresholds = pd.read_csv(RESULTS/"main_thresholds.tsv",sep="\t")
    ci = pd.read_csv(RESULTS/"main_bootstrap.tsv",sep="\t").set_index(["model","metric"])
    paired = ci.loc[("T1_minus_B1","accuracy")]
    m = main.reset_index()
    strict = thresholds[thresholds.target=="strict"].set_index("model")
    stage = RESULTS/"stici_chr22_random15_probe.tsv"
    if stage.exists():
        probe = pd.read_csv(stage,sep="\t")
        stici = "官方 STICI 在预定 Chr22 单窗口 random15 子集单独试跑，以下比较共用同一测试个体及位置。官方未定相 TSV 输出为硬判型，因此只在该单窗比较一致率和 NRC。其内部验证切分、目标函数、遮蔽及每窗训练方式与主试验不同。该窗口的训练输入含 4,617 个原始缺失，官方读入按默认未定相编码处理。这个结果只衡量该窗口和 CPU 小规模配置，不能外推到 STICI 的完整基准。\n\n| 模型 | 遮蔽数 | 返回可判读数 | 一致率 | NRC |\n|---|---:|---:|---:|---:|\n"+rows(probe,[("model",str),("n",int),("called",int),("accuracy",pct),("nrc",pct)])
    else:
        stici = "检查并试运行 [官方 STICI 源码](https://github.com/shilab/STICI/tree/465658a7eeb503172e214740ef31cfdac05d3d58)。官方探针的确切运行结果和已知限制见 `logs/stici_public.txt`。B1 使用原仓库的剂量距离和权重形式，调整为严格训练供体矩阵，与官方 STICI 独立。"
    fields=[("model",str),("accuracy",pct),("nrc",pct),("macro_f1",dec),("nonref_exact_f1",dec),
            ("dosage_r2_pooled",dec),("dosage_r2_site_mean",dec),("brier",dec),("ece",dec)]
    table=rows(m,fields)
    operators=rows(strict.reset_index(),[("model",str),("threshold",dec),("validation_coverage",pct),("test_coverage",pct),
                                         ("test_n",lambda x:f"{int(x):,}"),("test_accuracy",pct),("test_nrc",pct)])
    (REPORTS/"04_imputation_benchmark.md").write_text(f"""# 04　真实鸡 SV 填充验证

## 配对与传统对照

主测试集 227 只鸡，共 {int(main.loc['T1','n']):,} 个人工遮蔽 GT。五套遮蔽在同一批鸡和位点上重新抽取，因此合并结果不能把每格当独立观察。B0 用训练折位点三类计数加 0.5 后算概率，最高者即位点众数。B1 复用原工作流局部训练供体匹配的基本公式，以应用于独立测试鸡的矩形查询方案实现。每 32 个输出位点以物理中点筛选 1 Mb 内同窗上下文，在至少 8 个或约三分之一的共享位点上算平均平方剂量距离。保留距离最近的 64 个训练供体，至少 12 个有目标 GT 的有效供体，用 exp(−Δ距离/0.04) 加权及 0.5 先验伪权重。供体不足退回 B0。B2 为三层残差空洞 CNN，卷积核宽 7，扩张率为 1、2、4，使用与 Transformer 相同的输入特征和频率先验。T1 为本项目训练的 Transformer。

{stici}

## 指标与实测

NRC 的分母是任一侧为非参考的并集，分子是其中精确命中的 1 和 2。错误的 0→1 和 2→1 都会被惩罚。Macro-F1 为有支持类别的逐类 F1 等权平均。精确非参考 F1 将 1 和 2 的正确数汇总，仅当类别精确相同才算真阳性。
预测剂量为 p₁+2p₂，r² 同时报告跨位点汇总和逐位点结果等权均值。后者排除 n<8、真值或预测剂量恒定的位点。Brier 为三类概率相对 one-hot 真值的平方误差和，ECE 按预测最大概率的十个等宽区间计算加权的准确率差绝对值。概率温度由验证集最小化对数损失得到。

| 模型 | 一致率 | NRC | Macro-F1 | 非参考 F1 | 汇总 r² | 位点均 r² | Brier | ECE |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
{table}

T1 相对 B1 的一致率差为 {(main.loc['T1','accuracy']-main.loc['B1','accuracy'])*100:+.2f} 个百分点，按亲缘分量成对重采样 400 次的 95% 区间为 [{paired.low*100:+.2f}, {paired.high*100:+.2f}]。区间反映本测试队列及相关分量的条件不确定性。跨队列复现、不同遮蔽机制下的误差分布和训练种子波动需分别考察。分层表提供训练 MAF、训练缺失率、SV 长度、INS/DEL、染色体、群体与遮蔽机制结果。表内小于 100 格或少于 5 只个体的层不公开。

## 相同目标下的接纳覆盖率

严格工作点的验证目标为 96.9% 一致率、80% NRC，至少接受 200 格且非参考并集至少 30 格。每个模型取满足目标的最低网格阈值，用同一个阈值评估锁定测试集。另做 90% 与 60% NRC 的探索工作点，其结果见 TSV。测试曲线用于描述，阈值未用测试集调节。

| 模型 | 阈值 | 验证覆盖率 | 测试覆盖率 | 测试接纳数 | 测试接纳一致率 | 测试接纳 NRC |
|---|---:|---:|---:|---:|---:|---:|
{operators}

T1 在严格验证工作点覆盖 {strict.loc['T1','test_coverage']:.2%}，B1 为 {strict.loc['B1','test_coverage']:.2%}。T1 接纳子集的一致率为 {strict.loc['T1','test_accuracy']:.2%}、NRC 为 {strict.loc['T1','test_nrc']:.2%}。阈值迁移后仍应核对目标实际是否达成。仓库历史的 96.90% 接纳准确率和 1.43% 真实缺失恢复率来自另一面板和接纳规则，不能直接比较。当前测试的恢复率分母是有真值的人工遮蔽，没有为生产面板生成真实 NA 填充。

## 完整空间区块留出

预先使用三折中的 fold0 做人工遮蔽复验，留出 {int(spatial.n.iloc[0]):,} 个 random15/区块遮蔽 GT（501 只，10 区块）。训练折另剔除与测试有关联的亲缘分量，位点频率和模型均在本折重建。

| 模型 | 一致率 | NRC | Macro-F1 | 非参考 F1 | 汇总 r² | 位点均 r² | Brier | ECE |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
{rows(spatial,fields)}
""",encoding="utf-8")


if __name__=="__main__":
    build_benchmark()
