"""Build the edited scaling report from the measured release artifacts."""
import argparse
import json
from pathlib import Path
import re
import subprocess

import matplotlib
matplotlib.use("Agg")
from matplotlib.mathtext import math_to_image
from matplotlib.font_manager import FontProperties
import pandas as pd
from weasyprint import HTML

ROOT=Path(__file__).resolve().parent
NAME="ChickenSV_Transformer_Scaling_Report_CN"
T=("T_v01","T_medium","T_large")
B=("B1_v01","B1_medium","B1_large")
TAGS=("v0.1","中档","大档")
R=ROOT/"results"


def tsv(name):
    return pd.read_csv(R/(name+".tsv"),sep="\t")


def load(path):
    return json.loads(path.read_text())


def pct(value):
    return "—" if pd.isna(value) else f"{value:.2%}"


def pp(value):
    return f"{100*value:+.2f}"


def compile_manuscript():
    m=tsv("metrics").set_index("model")
    q=tsv("thresholds").query("target=='strict'").set_index("model")
    d=tsv("paired_deltas").set_index(["model","reference","metric"])
    s=tsv("strata")
    audit=load(R/"evaluation_audit.json")
    old=load(ROOT.parent/"results/main_T1_training.json")
    baseline_log=pd.read_csv(ROOT.parent/"logs/main_T1.tsv",sep="\t")
    meta=[old|{"context":64,"actual_train_observed":4005381,"seconds":old["total_seconds"],
               "peak_rss_mib":float(baseline_log.peak_rss_mib.max()),
               "epochs":old["epochs_completed"],"token_slots":int(baseline_log.token_slots.sum()),
               "masking_events":int(baseline_log.train_masks.sum()),
               "cpu_seconds":float(baseline_log.process_cpu_seconds.sum())}]
    for name in ("medium","large"):
        obj=load(R/f"{name}_train.json")
        run_log=pd.read_csv(ROOT/"logs"/f"{name}.tsv",sep="\t")
        meta.append(obj|{"context":obj["config"]["context"],"cpu_seconds":float(run_log.cpu_seconds.sum())})
    context_audit=tsv("context_audit").query("mechanism=='random15'")
    neighbours="、".join(str(int(k)) for k in context_audit.visible_neighbours_median)
    span_bp="、".join(f"{k/1e6:.2f}" for k in context_audit.median_window_span_bp)
    ce=m.loc[list(T),"validation_ce"]
    ce_direction="连续下降" if (ce.diff().dropna()<0).all() else ("连续上升" if (ce.diff().dropna()>0).all() else "非单调")
    donor_trajectory="、".join(pct(m.loc[name,"accuracy"]) for name in B)
    t_coverage_growth=pp(q.loc["T_large","test_coverage"]-q.loc["T_v01","test_coverage"])
    strict_note = ("至少一个模型通过了双目标" if q.meets_test_targets.any()
                   else "六个模型的测试接纳子集一致率均未达 96.9%")
    main=d.loc[("T_large","T_v01","accuracy")]
    ext=d.loc[("T_large","B1_large","accuracy")]
    p=[]
    for tag,row in zip(TAGS,meta,strict=True):
        p.append(f"| {tag} | {row['parameters']:,} | {row['context']} | {row['train']:,} | {row['actual_train_observed']:,} | {row['epochs']} / {row['best_epoch']} | {row['token_slots']:,} |")
    conditions="\n".join(p)
    n=[]
    for variant in T+B:
        r=m.loc[variant]
        n.append(f"| {variant} | {r.validation_ce:.5f} | {r.test_ce:.5f} | {pct(r.accuracy)} | {pct(r.nrc)} | {r.macro_f1:.4f} | {r.dosage_r2_site_mean:.4f} | {r.brier:.4f} |")
    overall="\n".join(n)
    p=[]
    for tag,row in zip(TAGS,meta,strict=True):
        p.append(f"| {tag} | {row['seconds']/60:.2f} | {row['cpu_seconds']/60:.2f} | {row['peak_rss_mib']:.0f} | {row['masking_events']:,} | {row['token_slots']/row['seconds']:,.0f} |")
    resources="\n".join(p)
    p=[]
    for name,r in q.iterrows():
        threshold="—" if pd.isna(r.threshold) else f"{r.threshold:.3f}"
        p.append(f"| {name} | {threshold} | {pct(r.validation_coverage)} | {int(r.test_accepted):,} | {pct(r.test_coverage)} | {pct(r.test_accuracy)} | {pct(r.test_nrc)} | {'是' if r.meets_test_targets else '否'} |")
    thresholds="\n".join(p)
    masks=s[(s.dimension=="mechanism")&(s.model.isin(T))].pivot(index="level",columns="model",values=["n","accuracy","nrc"])
    mask_table="\n".join(f"| {k} | {int(masks.loc[k,('n','T_v01')]):,} | "+
                         " | ".join(f"{pct(masks.loc[k,('accuracy',i)])} / {pct(masks.loc[k,('nrc',i)])}" for i in T)+" |"
                         for k in ("random05","random15","random30","block15","structured15"))
    val_deltas=[float(-a) for a in ce.diff().dropna()]
    pp_1=m.loc[T[1],"accuracy"]-m.loc[T[0],"accuracy"]
    pp_2=m.loc[T[2],"accuracy"]-m.loc[T[1],"accuracy"]
    significance="区间包含零" if main.lo<=0<=main.hi else "区间未跨零"
    donor_position="高于" if ext.delta>0 else "低于" if ext.delta<0 else "等于"
    return rf"""# 摘要与主要结论

本报告更新了 v0.1 的主要教学问题。研究对象为真实鸡结构变异（SV），目标是利用同一只鸡的邻近基因型恢复人工遮蔽 GT。我们同时扩大三项规模：可训练参数数、同染色体窗口长度和训练鸡只数量。冻结 227 只主测试鸡及 **{audit['test_masks']:,} 个原始可判读遮蔽位置**，使用相同位置比较原模型、两个扩容模型和各自的局部供体法。

在同一批 **{audit['validation_masks']:,}** 个比较用验证掩码上，三个档位的交叉熵依次为 **{ce.iloc[0]:.5f}、{ce.iloc[1]:.5f}、{ce.iloc[2]:.5f}**，沿本次扩容路径{ce_direction}。锁定测试集一致率依次为 **{pct(m.loc[T[0],'accuracy'])}、{pct(m.loc[T[1],'accuracy'])}、{pct(m.loc[T[2],'accuracy'])}**。大档相对 v0.1 的配对差为 **{pp(main.delta)} 个百分点**，95% 区间 **[{pp(main.lo)}, {pp(main.hi)}]**（{significance}）。大档相对同窗口和训练样本的供体法{donor_position} **{abs(ext.delta)*100:.2f} 个百分点**。 各档供体法一致率依次为 **{donor_trajectory}**。在当前训练预算下，联合扩容没有改善 Transformer 的填充表现。

这三档只覆盖模型、数据与上下文同时变化的一条路径。报告将“这条路径的收益”与“能否拟合可外推 scaling law”分开判断。每档只训练一个种子。本设计无法独立估计增加一项资源的贡献，也无法用这三点验证通用幂律。

# 1　什么叫 scaling law

模型越大，就有更多可学习的函数，但泛化仍取决于可观测信息、有效训练样本、窗口和计算预算。语言模型研究通常测量模型容量和数据增加后，验证损失是否以稳定速度降低。它们给出的关系来自各自的数据分布和任务。鸡结构变异的剂量只有三个标签，个体之间有亲缘，同一个体的近邻标记有 LD，重复遮蔽同一矩阵也会反复利用相同真值。

用一个经验模型说明要测量什么。令 P 为参数数、D 为训练数据规模，L 为相同分布上的验证损失。常见假设是两种资源分别带来边际递减。

$$
\mathcal{{L}}(P,D)=\mathcal{{L}}_{{\infty}}+A P^{{-\alpha}}+B D^{{-\beta}}
$$

L∞ 表示该设置下的损失下限，A、B 是与任务有关的常数，α、β 控制两种资源的边际收益。这里还共同改变了窗口长度 W。可读的遗传范围本身发生变化，L∞ 也可能改变。因此，不能把三个点拿去同时拟合下限、两个指数和窗口效应。本报告做的是更基本的检验：在相同验证和测试问题上，三档是否持续提高，收益是否延伸到非参考判型和高置信覆盖率，以及代价有多大。

语言模型的实证背景见 [Kaplan 等](https://arxiv.org/abs/2001.08361) 与 [Hoffmann 等](https://arxiv.org/abs/2203.15556)。

# 2　真实数据、训练扩容与防泄漏

冻结 GT-only 面板有 1,505 只鸡。沿用 v0.1 的 3,965 个二倍体常染色体 SV，来自 Chr1、Chr5、Chr10 的前 10 Mb 和 Chr22 的选定记录。所有 GP 预测的真值仍是未填充的原始观测 GT。原始缺失可作为输入 Token，但在损失与验证标签中排除。没有 DP/GQ，因此分型错误与填充错误仍难区分。

| 档位 | 参数数 | SV / 窗 | 训练鸡 | 原始可判读训练格 | 实际 / 最佳轮次 | 累计 Token 槽位 |
|---|---:|---:|---:|---:|---:|---:|
{conditions}

原训练集 1,051 只。用预定随机顺序从原验证集抽取完整亲缘连通分量，建立嵌套训练子集。中档增加 60 只，大档增加 125 只。最终余下 102 只为共同验证。大档相对 v0.1 新增 **11.9% 的训练鸡**，参数为 **{meta[-1]['parameters']/meta[0]['parameters']:.2f} 倍**，最大窗口为 **4 倍**。两档复用同一个固定的主测试队列。三个档位使用同一批位点。扩大窗口只改变每次可见的标记范围。

基线使用 v0.1 已发布、冻结的最佳权重，其历史检查点由当时的 227 只验证鸡选出。新模型的检查点使用剩下 102 只的阶段内验证损失选出。最终比较重放 102 只共同验证和 227 只测试的相同人工遮蔽格。这是旧测试的严格配对扩容比较，仍需一个从未用于前序研发的外部鸡队列作确认。逐个体身份映射和预测概率留在服务器。

# 3　更长窗口提供了什么

GT 0、1、2 分别是参考纯合、杂合和替代纯合。NA、MASK、PAD 分别表示原始缺失、人工藏起的真值和序列填充。三个模型共享染色体、位置、长度和变异类型等输入，不跨染色体读取。更大的中间通道可编码更多上下文模式。扩大窗口允许每个 MASK 同时读取更多近邻，实际 bp 范围随每条染色体的标记密度变化。例如，同一长度的两个窗口可以覆盖不同的物理距离。

在 random15 的共同测试掩码上，各档可读已观测邻居数的中位数依次为 **{neighbours}**。对应窗口物理跨度中位数为 **{span_bp} Mb**。表格按遮蔽机制保存于 results/context_audit.tsv。

每头最多计算 W² 个位置对。64、128、256 个 SV 对应 4,096、16,384、65,536 个位置对。一个固定数量的 Token 如果被分在更长的窗口，注意力成本也会上升。三档的宽度分别为 48、72、96，均为两层、四头。高档付出的计算成本来自注意力矩阵、较宽的前馈层和更大的中间激活。它的性能差还可能由位点先验更新、训练鸡构成、窗口边界和优化程度产生。

两档采用 33 个逻辑 CPU 的独立亲和性掩码，共使用该 88 线程研发工作站的 66 个逻辑 CPU 配额。每个档位在相同基因型上做 smoke test 后并行训练。v0.1 是已有 6 线程记录，历史墙钟和本次不同，速度不能直接解释为理论 FLOP 比。

| 档位 | 墙钟 min | 进程 CPU min | 峰值 RSS MiB | 掩码事件数 | Token 槽位 / 墙钟秒 |
|---|---:|---:|---:|---:|---:|
{resources}

峰值 RSS 含 Python、PyTorch、数据与优化器。累计掩码事件包含重复暴露，同一只鸡的连锁基因型也不能按每格当成独立样本。固定批次槽位仅使 Token 暴露近似可比，不能约束 FLOPs 或实际观测数相等。

# 4　如何做公平比较

先沿用五种遮蔽情景。R05、R15、R30 为随机比例，Block15 优先取连续区块，Structured15 复用原方法的训练缺失模板。所有模型读取相同被遮蔽输入，MASK 真值不流入优化，测试真值只用于评价。旧模型的测试概率保存在原实验档案，本次用原温度恢复等价 logits，再与新模型一起在同一验证子集重新拟合温度。

三个 B1 供体法各使用与同档 Transformer 相同的训练鸡和最大染色体窗口，并在这个范围内保留原算法 1 Mb 筛选、共享位点和供体最低数量要求。窗口级模型在较长范围内拥有非线性学习能力，供体法也从扩大参考样本和匹配范围获得可能收益。T_large 对 B1_v01 衡量整个扩容系统相对历史基线，T_large 对 B1_large 衡量同条件模型比较。

交叉熵读概率，一致率读硬判。NRC 只在预测或真实至少一侧为非参考的位置评分，且要求精确判对 1 或 2。若设总对数损失的 N 个目标真值为 yᵢ，则常见计算为

$$
\mathrm{{CE}}=-\frac{{1}}{{N}}\sum_{{i=1}}^{{N}}\log p_i(y_i)
$$

N 是可判读且人为遮蔽的 GT 数量。pᵢ(yᵢ) 是模型给正确剂量的概率。一个模型即使没改变硬判，也能因为给正确类别更高概率而降低交叉熵。这是概率预测与科学用途分开读取的原因。

# 5　联合扩容曲线与比较结果

| 模型 | 验证 CE | 测试 CE | 测试一致率 | NRC | Macro-F1 | 位点均 r² | Brier |
|---|---:|---:|---:|---:|---:|---:|---:|
{overall}

共同验证 CE 从原模型到中档的降低量为 **{val_deltas[0]:+.5f}**，从中档到大档为 **{val_deltas[1]:+.5f}**。测试一致率对应变动为 **{pp(pp_1)}** 与 **{pp(pp_2)}** 个百分点。比较步长的参数倍率分别为 **{meta[1]['parameters']/meta[0]['parameters']:.2f}** 与 **{meta[2]['parameters']/meta[1]['parameters']:.2f}**，同时多了不同数量的鸡与不同长度的窗口。这里可以描述每一步收益，无法把两步差异直接归因于参数的边际递减。

以亲缘分量为单位做成对 bootstrap，400 次重采样，带着同一分量中各只鸡的所有遮蔽格一起重采样。大档与同规模供体法的测试一致率差 95% 区间为 **[{pp(ext.lo)}, {pp(ext.hi)}]** 个百分点。置信区间反映这批测试鸡的相关性与组成，训练随机种子和外部地理或品种分布的变化仍需补测。

# Figure S1　联合 scaling 轨迹

<div class="plate">

![Joint scaling trajectory](../figures/joint/joint.svg)

**English caption.** A, Cross-entropy on shared validation and test genotype calls. B, Test concordance against the resource-matched donor at each level, with paired-cluster diagnostic intervals reported in Figure S2. C, Coverage at the validation-defined strict operating point. D, Measured wall time.

**中文解读。** 横轴的三个点同时改变参数、窗口和训练鸡。A 的统一交叉熵可看经验趋势，C 中空心点表示测试接纳准确率或 NRC 未达到目标。逐点数值来自结果 TSV。

</div>

# 6　可靠接纳与薄弱情景

主工作点要求验证接纳一致率至少 96.9%、NRC 至少 80%，接纳至少 200 格且非参考并集至少 30 格。每个模型先在验证集拟合温度，再选择达到目标的最低网格阈值。以下测试的“达到”列按相同两个目标认定。

| 模型 | 阈值 | 验证覆盖 | 测试接纳数 | 测试覆盖 | 接纳一致率 | 接纳 NRC | 达到双目标 |
|---|---:|---:|---:|---:|---:|---:|---|
{thresholds}

大档 Transformer 相对原模型的测试接纳覆盖仅变化 **{t_coverage_growth} 个百分点**。{strict_note}。判断可靠填充需要同时检查覆盖和实测接纳准确率。

整体掩码准确率的改善可以来自常见基因型。下表同时报告一致率和 NRC，分析收益在多少种遮蔽条件里出现。结构化遮蔽借用真实缺失倾向，是一种可核验的压力测试。实际 NA 仍没有真值。

| 情景 | 测试掩码 | v0.1 一致率 / NRC | 中档一致率 / NRC | 大档一致率 / NRC |
|---|---:|---:|---:|---:|
{mask_table}

# Figure S2　配对变化与误差诊断

<div class="plate">

![Model gains and errors](../figures/errors/errors.svg)

**English caption.** A–B, Paired differences in held-out test concordance and NRC with 95% kinship-component bootstrap intervals. C, NRC for each masking regime. D, Descriptive test risk–coverage curves.

**中文解读。** 每个对照共享测试掩码和重采样个体。测试曲线可检查接纳排序，正式工作点仍只用验证信息选择。

</div>

# Figure S3　学习曲线与运行代价

<div class="plate">

![Training trajectories](../figures/training/training.svg)

**English caption.** A, Training cross-entropy under fresh batch masks. B–C, Validation loss used for checkpoint selection against epoch and measured wall time. D, Process CPU seconds per wall second.

**中文解读。** B–C 的曲线用于观察各档训练是否饱和，阶段内验证抽样窗口与遮蔽不完全相同，跨档应优先比较 S1 同一批掩码重放后的验证值。D 的活动 CPU 当量是实测进程时间比，可低于 33 线程亲和性配额。它不会把等待内存、同步或串行工作算作并行计算。

</div>

# 7　当前证据与下一步阈值

当前数据支持描述联合扩容路径上的观测变化，不能稳定推断某个幂律指数。特别是 3,965 个 SV 的总体位置数未变，训练新纳入的鸡来自同一冻结队列。重复训练同一面板、扩大窗口和新增独立外部品种提供的信息不同。数据配对、验证先验和升档消融都需要保留这些区别。

下一轮可以先冻结相同 102 只验证组和另一个从未评估的新队列，训练三类单轴对照。固定 128 窗口比较参数，固定中档网络比较 64/128/256 窗口，固定模型和窗口比较亲缘组抽样的鸡只数量。每个尺度至少三个初始化种子，报告共用验证 CE、锁定测试 NRC、严格工作点测试覆盖率和误差区间。如果有足够多规模点，再比较幂律、平台和非单调模型的预测误差。只有在长窗与扩大样本的强供体、独立区域和罕见 GT 对照下均经得起检验，才值得按更高算力扩展训练。

v0.1 的研究还发现遗传表征第一轴与原始缺失率高度相关。本次重训集中于基因型填充 scaling。遗传表示、Attention–LD、环境预测、STICI 和正式 GEA 生产结果分别适用于原报告记录的实验范围，不作为本次扩容结论的证据。详见 [v0.1 研究报告](../../ChickenSV_Transformer_Demo_Report_CN.pdf)。

# 8　复现与核验

配置为 scaling/configs/joint.json。两档训练入口是 bash scaling/run.sh，独立评估使用 python -m scaling.evaluate，报告和科研图由 bash scaling/build_report.sh 生成。按 epoch 保存 optimizer、随机数状态和最佳权重。模型重载沿用冻结观察面板，训练和评估前检查面板、分区和检查点的 SHA-256。

公开统计保留共同掩码分母、每规模训练数据量、配对区间、分层结果和曲线。逐个体概率、真值和样本信息保存在工作站的受限目录。主评估覆盖全部五种遮蔽机制。三档共同候选掩码有 {audit['test_masks']:,} 格，原测试鸡总数 {audit['test_birds']}。项目 SHA256SUMS 用于核对再分发文件。
"""


def render(reuse_markdown=False):
    source = ROOT/"reports"/(NAME+".md")
    ensure = ROOT/"private"/"report_render"
    ensure.mkdir(parents=True,exist_ok=True)
    if not reuse_markdown:
        source.write_text(compile_manuscript(),encoding="utf-8")
    n=0
    def equations(match):
        nonlocal n
        n+=1
        p=ensure/f"formula_{n}.svg"
        formula=" ".join(match[1].split())
        math_to_image("$"+formula+"$",p,prop=FontProperties(size=14),format="svg",color="#21374b")
        return f'<img class="math" src="{p.as_uri()}" alt="Equation {n}">'
    txt=re.sub(r"\$\$\s*(.*?)\s*\$\$",equations,source.read_text(),flags=re.S)
    run=subprocess.run(["pandoc","--from=markdown+raw_html","--to=html5","--standalone","--toc","--toc-depth=1",
                        "--metadata=pagetitle:ChickenSV-Transformer scaling","--metadata=lang:zh-CN"],
                        input=txt,text=True,capture_output=True,check=True)
    cover="""<section class="cover">
<h1>ChickenSV-Transformer<br>联合扩容实验</h1>
<p>真实鸡结构变异 · 规模规律如何检验</p>
<p>研究与教学报告 · v0.2</p>
<hr><p>固定测试鸡与遮蔽位置 · 三档资源配对比较</p>
</section>"""
    html=run.stdout.replace('<nav id="TOC"',cover+'\n<h2>目录</h2>\n<nav id="TOC"',1)
    html=html.replace("</nav>","</nav><main>",1).replace("</body>","</main></body>",1)
    css=ROOT.parent/"reports"/"report.css"
    html=html.replace("</head>",f'<link rel="stylesheet" href="{css.as_uri()}"></head>',1)
    html=html.replace("</head>",'<style>@page { @top-left { content: "ChickenSV-Transformer · v0.2 scaling"; } }</style></head>',1)
    (ensure/"report.html").write_text(html)
    doc=HTML(string=html,base_url=str(ROOT/"reports")+"/").render()
    file=ROOT/(NAME+".pdf")
    doc.write_pdf(file)
    print(f"Rendered {len(doc.pages)} pages, {n} formulas, {file.stat().st_size:,} bytes")


if __name__=="__main__":
    a=argparse.ArgumentParser()
    a.add_argument("--reuse-markdown",action="store_true")
    render(a.parse_args().reuse_markdown)
