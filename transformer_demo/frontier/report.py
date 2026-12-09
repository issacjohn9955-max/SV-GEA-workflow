"""Render data-linked CPU experiment figures and Chinese validation report."""
import json
from pathlib import Path
import re
import subprocess
import sys

import numpy as np
from weasyprint import HTML

from .settings import MODULE,ROOT,SPEC

sys.path.insert(0,str(MODULE.parent/"figures"))
from style import COLORS, finish, pd, plt

NAMES={"small":"LD16 50k","large":"LD16 186k","wide":"LD16 408k",
      "Hybrid_small":"Hybrid 50k","Hybrid_large":"Hybrid 186k","Hybrid_wide":"Hybrid 408k",
      "Donor":"Local donor","Prior_LD8":"LD8 incumbent","Prior_hybrid":"LD8 hybrid incumbent"}
SIZES=tuple(SPEC["sizes"])
GEA_NAMES={"PC5":"PC5","PC8":"PC8","PC5_missing":"PC5 + missingness",
           "PC5_LOCO":"PC5 + LOCO","PC5_LOCO_resid":"PC5 + residual LOCO"}
R=ROOT/"results"


def tsv(name):
    return pd.read_csv(R/(name+".tsv"),sep="\t")


def read(name):
    return json.loads((R/(name+".json")).read_text())


def pp(x):
    return f"{100*x:+.2f}"


def percent(x):
    return "—" if pd.isna(x) else f"{x:.2%}"


def paired_gea():
    rng=np.random.default_rng(SPEC["seed"]+1562)
    output=[]
    for fold,stem in enumerate(("gea","gea_fold1")):
        f=tsv(stem+"_simulation_replicates")
        for (scale,effect),rows in f.groupby(["scale_km","effect"]):
            for metric in ("nominal_null_rate","false_discovery_fraction","power","ci_coverage"):
                p=rows.pivot(index="replicate",columns="model",values=metric)
                if p.PC5.isna().all():
                    continue
                for m in ("PC5_LOCO","PC5_LOCO_resid"):
                    if m not in p:
                        continue
                    delta=(p[m]-p.PC5).to_numpy()
                    boot=delta[rng.integers(len(delta),size=(400,len(delta)))].mean(axis=1)
                    low,high=np.quantile(boot,[.025,.975])
                    output.append(dict(fold=fold,scale_km=scale,effect=effect,model=m,metric=metric,
                                       delta=float(delta.mean()),low=low,high=high))
    p=pd.DataFrame(output)
    p.to_csv(R/"gea_paired.tsv",sep="\t",index=False)
    return p


def curves():
    grid=tsv("budget_grid")
    test=tsv("test_metrics").set_index("model")
    oper=tsv("operating_points").query("target=='strict'").set_index("model")
    fig,axes=plt.subplots(2,2,figsize=(8.4,5.9),layout="constrained")
    a,b,c,d=axes.flat
    for j,size in enumerate(SIZES):
        s=grid[grid["size"]==size]
        a.plot(s.updates,s.validation_ce,"o-",color=COLORS[j],label=NAMES[size])
    for j,(updates,q) in enumerate(grid.groupby("updates")):
        z=q.sort_values("parameters")
        b.plot(z.parameters,z.validation_ce,"o-",color=COLORS[j],label=f"{updates:,} updates")
    a.set(xlabel="Optimizer updates",ylabel="Shared validation cross-entropy",title="Training budget at fixed width")
    b.set(xlabel="Trainable parameters",ylabel="Shared validation cross-entropy",xscale="log",title="Width at fixed training budget")
    b.set_xticks(grid.parameters.unique(),[f"{v/1000:.0f}k" for v in grid.parameters.unique()])
    b.minorticks_off()
    a.legend(frameon=False);b.legend(frameon=False)
    keys=("Donor","Prior_hybrid","small","large","wide","Hybrid_small","Hybrid_large","Hybrid_wide")
    for i,key in enumerate(keys):
        c.scatter(test.loc[key,"accuracy"]*100,i,s=23,color=COLORS[0] if key in keys[:2] else COLORS[2])
        row=oper.loc[key]
        d.scatter(row.coverage*100,i,s=24,facecolors=COLORS[1] if row.test_passed else "none",edgecolors=COLORS[1])
    for ax in (c,d):
        ax.set_yticks(range(len(keys)),[NAMES[k] for k in keys])
        ax.invert_yaxis()
    c.set(xlabel="Locked test concordance (%)",title="691,907 shared masked GT")
    d.set(xlabel="Strict validation rule: test coverage (%)",title="Filled point = test targets met")
    out=ROOT/"figures"/"capacity"
    out.mkdir(exist_ok=True,parents=True)
    finish(fig,axes.ravel(),out,"ChickenSV · width and training budget")


def spatial_figure():
    fig,axes=plt.subplots(2,2,figsize=(8.3,5.8),layout="constrained")
    a,b,c,d=axes.flat
    spatial=tsv("spatial_fill_metrics").set_index("model")
    op=tsv("spatial_fill_thresholds").query("target=='strict'").set_index("model")
    for i,model in enumerate(spatial.index):
        a.bar(i,100*spatial.loc[model,"accuracy"],color=COLORS[i])
        b.scatter(i,100*op.loc[model,"coverage"],s=35,color=COLORS[i],label=model)
    a.set(xticks=range(3),xticklabels=spatial.index,ylabel="Concordance (%)",title="Observed GT · held-out spatial fold 2")
    a.set_ylim(max(0,100*spatial.accuracy.min()-2),100*spatial.accuracy.max()+1)
    b.set(xticks=range(3),xticklabels=spatial.index,ylabel="Accept fraction (%)",title="Validation-selected thresholds")
    for fold,stem in enumerate(("gea","gea_fold1")):
        frame=tsv(stem+"_simulation_metrics").query("effect==0.95")
        for j,(name,x) in enumerate(frame.groupby("model")):
            label=GEA_NAMES[name]
            ax=(c,d)[fold]
            ax.plot(100*x.fdr,100*x.power,"o-",color=COLORS[j],label=label,ms=4)
        ax.set(xlabel="Mean false discovery fraction (%)",ylabel="Power (%)",title=f"LOCO GEA · spatial fold {fold}")
        ax.axvline(10,ls=":",lw=.8,c=".5")
        ax.legend(frameon=False,fontsize=6,ncol=2)
    home=ROOT/"figures"/"spatial"
    home.mkdir(exist_ok=True,parents=True)
    finish(fig,axes.ravel(),home,"ChickenSV · spatial imputation and GEA calibration")


def manuscript():
    a=read("evaluation_audit"); b=read("spatial_fill_audit")
    c=read("gea_audit"); d=read("gea_fold1_audit")
    grid=tsv("budget_grid")
    m=tsv("test_metrics").set_index("model")
    s=tsv("spatial_fill_metrics").set_index("model")
    ds=tsv("spatial_fill_deltas").query("model=='Hybrid' and metric=='accuracy'").iloc[0]
    select=a["primary_hybrid"]
    pairs=tsv("paired_deltas").set_index(["model","reference","metric"])
    dx=pairs.loc[(select,"Prior_hybrid","accuracy")]
    nr_change=pairs.loc[(select,"Prior_hybrid","nrc")]
    strict=tsv("operating_points").query("target=='strict'").set_index("model")
    current=strict.loc[select]
    sd=tsv("spatial_fill_thresholds").query("target=='strict'").set_index("model")
    g0=tsv("gea_simulation_metrics")
    g1=tsv("gea_fold1_simulation_metrics")
    grid_report=[]
    for steps,t in grid.groupby("updates"):
        t=t.set_index("size").loc[list(SIZES)]
        grid_report.append(f"| {steps:,} | "+" | ".join(f"{x:.5f}" for x in t.validation_ce)+" |")
    test_report=[f"| {NAMES[k]} | {r.accuracy:.2%} | {r.nrc:.2%} | {r.test_calibrated_ce:.5f} |" for k,r in m.iterrows()]
    spatial_report=[f"| {k} | {r.accuracy:.2%} | {r.nrc:.2%} | {sd.loc[k,'coverage']:.2%} | {percent(sd.loc[k,'test_accuracy'])} |" for k,r in s.iterrows()]
    gea_report=[]
    for i,f in enumerate((g0,g1)):
        for r in f.query("effect==0.95").itertuples():
            gea_report.append(f"| {i} | {r.scale_km} | {GEA_NAMES[r.model]} | {r.fdr:.2%} | {r.power:.2%} | {r.ci_coverage:.2%} |")
    desc=grid.sort_values(["updates","parameters"]).groupby("updates").apply(lambda x:(x.validation_ce.diff().dropna()<0).all(),
                                                                       include_groups=False)
    monotone="、".join(f"{int(u):,}" for u in desc.index[desc]) or "无"
    fold1_scenario=g1.query("scale_km==750 and effect==0.95").set_index("model")
    power_pair=tsv("gea_paired").query("fold==1 and scale_km==750 and effect==0.95 and model=='PC5_LOCO_resid' and metric=='power'").iloc[0]
    first=d["held_out_missing_spearman"][0]
    residual=d["residualized_missing_spearman"][0]
    return f"""# 摘要

本轮在非 Master 工作站用 CPU 分别检验模型规模、训练预算、空间区块泛化和 LOCO 结构校正。CUDA 留待独立证据足够时再整理。

主填充测试保留 227 只鸡和 **{a['test_masks']:,} 个**既有遮蔽 GT。用验证集选出的新组合 **{NAMES[select]}** 的一致率为 **{m.loc[select,'accuracy']:.2%}**，同条件局部供体为 **{m.loc['Donor','accuracy']:.2%}**，此前最强 LD8 组合为 **{m.loc['Prior_hybrid','accuracy']:.2%}**。相对上一版组合的配对差 **{pp(dx.delta)} 个百分点**，95% 区间 **[{pp(dx.low)}, {pp(dx.high)}]**。相对上一版组合，NRC 变化 **{pp(nr_change.delta)} 个百分点**，95% 区间 **[{pp(nr_change.low)}, {pp(nr_change.high)}]**。新版提高总体一致率的同时，非参考一致率并未同步改善。独立空间留出另得组合 **{s.loc['Hybrid','accuracy']:.2%}**，供体 **{s.loc['Donor','accuracy']:.2%}**，配对差区间 **[{pp(ds.low)}, {pp(ds.high)}]** 个百分点。

GEA 实验使用真实组层 GT 与合成空间暴露、已知注入效应。剔除技术缺失成分降低了表征与缺失率的耦合，但需要同时比较假阳性和功效，不能凭表征看起来更干净就升级正式工作流。

# 1　容量和训练预算对照

三档继续使用交叉拟合的 LD 条件证据。把最多 8 个邻居放宽到 16，并将条件概率收缩伪计数由 15 改为 20。这两个变化与训练预算都属于与旧版的成套比较。三档之间只改宽度及与其配套的 FFN，使用同批 1,176 只训练鸡、102 只验证鸡、256-SV 窗口和共享遮蔽流。每组 3 轮时保存当时验证最优权重。表内损失用统一 **{a['val_masks']:,}** 个共同验证 GT 评分。每档一训练种子。

| 更新数 | 49,988 参数 | 185,988 参数 | 408,004 参数 |
|---:|---:|---:|---:|
{chr(10).join(grid_report)}

模型越宽且验证损失逐档下降的预算为 **{monotone}**。同样的更新与 Token 数没有限制模型执行相同 FLOPs，408k 模型实际需更多计算。三档三个预算只估计本设计的经验趋势，无法鉴别外推幂律。三档行间权重由验证损失决定，锁定测试的可见历史结果也不能代替下一份完全独立队列。

| 主测试模型 | 一致率 | NRC | 校准 CE |
|---|---:|---:|---:|
{chr(10).join(test_report)}

验证集要求 96.9% 一致率及 80% NRC 时，所选组合的测试覆盖率为 **{current.coverage:.2%}**，接纳一致率为 **{percent(current.accuracy)}**，双指标验收为 **{'通过' if current.test_passed else '未通过'}**。

# 图 A　固定资源轴的填充比较

<div class="plate">

![Capacity and budget](../figures/capacity/capacity.svg)

A 与 B 使用同一批验证掩码，分别呈现相同宽度下增加更新、相同更新下增加宽度。C 与 D 为固定测试集。D 标注测试是否达到验证预设的 96.9% 一致率及 80% NRC。

</div>

# 2　独立空间区块填充

空间 fold {b['fold']} 测试 **{b['birds_test']} 只、{b['blocks_test']} 个区块、{b['test_masks']:,} 个**原始可判读遮蔽 GT。用剩余区块自监督训练，并移除所有触及测试的已识别亲缘分量，保留 {b['train']} 训练和 {b['validation']} 验证个体。该折只做预定的 random15 和 block15。每种模型共享测试位置、遗传范围和供体鸡。此测试跨区域，但来自同一冻结研究队列。

| 模型 | 一致率 | NRC | 严格门槛覆盖 | 测试接纳一致率 |
|---|---:|---:|---:|---:|
{chr(10).join(spatial_report)}

组合权重和覆盖阈值均由该折验证集拟合。空间测试的命中率与覆盖一起报告，未观测 NA 没有验证真值。

# 3　GEA 结构校正可行性

对 Chr{c['target_chromosome']} 的 {c['target_loci']} 个真实 SV 做组层应答。训练编码器、LD 表、PCA、位点频率和表征汇聚均排除整条 Chr22。两折分别在 **{c['groups']}、{d['groups']} 个未进各自训练的环境组**上运行，亲缘分量也分开。模型形态为地理项 + PC5、加三个 PC、加缺失率或加 LOCO 表征；这些试验未重现正式 PC5 + LFMM2 K10。原正式配置是后续更广验证应采用的对照。

在保留真实观察结构的剂量响应上合成暴露。暴露由训练定义的祖源方向、原始缺失和 750 / 1,500 km 空间变化组合。每尺度独立生成 200 次，比较全零和效果注入；在 12 个随机候选位点上加入 0.60 或 0.95 标准化剂量单位的正负效应。BH 阈值预设为 0.10。表格用较大注入效应 0.95，完整结果记录 0 和 0.60。假发现分数对没有发现的重复赋零。

| 空间折 | 尺度 km | 校正 | 平均 FDR | 功效 | 非零效应 95% 区间覆盖 |
|---:|---:|---|---:|---:|---:|
{chr(10).join(gea_report)}

第二折是基于第一折缺失率诊断设计的后续验证。仅用训练个体逐染色体缺失率及其平方拟合岭回归，从表征中投影掉关联成分，再用训练残差拟合三个主轴。留出组第一轴与缺失率的 Spearman 相关，从 **{first:+.3f}** 降到 **{residual:+.3f}**。这一改进表明技术耦合可以缓解。在 750 km、效应 0.95 的情景，残差化 LOCO 的功效为 **{fold1_scenario.loc['PC5_LOCO_resid','power']:.2%}**，PC5 为 **{fold1_scenario.loc['PC5','power']:.2%}**。功效差的配对蒙特卡洛 95% 区间为 **[{pp(power_pair.low)}, {pp(power_pair.high)}]** 个百分点。该区间描述给定真实队列及模拟过程下的重复误差，不能替代外部队列。当前证据不足以将表征升级为正式 GEA 校正项。

# 图 B　空间填充与 GEA 校准

<div class="plate">

![Spatial results](../figures/spatial/spatial.svg)

A 与 B 为留出区块的真实观察 GT 遮蔽。C 与 D 为真实组层剂量结合合成效应的功效—FDR 对照。每条连线连接两个空间尺度，图中的功效不代表正式关联的发现数。

</div>

# 4　证据边界与复现

填充能力与 GEA 检验有效性使用不同评价目标。填充比较优先看一致率、NRC、验证选定阈值的外部覆盖及概率误差。群体结构校正需要固定或降低误报的同时保留已知效应。如果加入协变量压低功效或出现不稳定 FDR，后续需要在更广空间重复和正式 PC5/K10 对照中校准。超过局部供体法的预测分数本身不证明校正有效，也不能为真实 NA 提供独立真值。

运行入口是 `bash frontier/run.sh`，进度 `bash frontier/status.sh`。程序使用冻结观察面板，并复用既有遮蔽重放代码。训练、模拟和评估结果全部保存为 TSV/JSON，原始矩阵、逐样本预测和含标识的中间文件保存在受限目录。模型权重及公开文件可用 `SHA256SUMS` 校验。
"""


def main():
    paired_gea()
    curves()
    spatial_figure()
    source=ROOT/"reports"/"frontier_CN.md"
    text=manuscript()
    if all((R/f"architecture_fold{fold}.tsv").exists() for fold in (0,1)):
        from .architecture_report import addendum
        text += "\n\n"+addendum()
    source.write_text(text,encoding="utf-8")
    proc=subprocess.run(["pandoc","--from=markdown+raw_html","--to=html5","--standalone","--toc","--toc-depth=1",
                         "--metadata=pagetitle:ChickenSV 验证","--metadata=lang:zh-CN"],
                        input=source.read_text(),text=True,capture_output=True,check=True)
    cover="""<section class="cover"><h1>ChickenSV-Transformer<br>容量与 GEA 可行性验证</h1>
<p>真实基因型填充 · 双空间验证 · LOCO 校准</p><p>CPU 研发报告</p></section>"""
    html=proc.stdout.replace('<nav id="TOC"',cover+'\n<h2>目录</h2>\n<nav id="TOC"',1)
    html=html.replace("</nav>","</nav><main>",1).replace("</body>","</main></body>",1)
    css=MODULE.parent/"reports"/"report.css"
    html=html.replace("</head>",f'<link rel="stylesheet" href="{css.as_uri()}"></head>',1)
    doc=HTML(string=html,base_url=str(source.parent)+"/").render()
    pdf=ROOT/"ChickenSV_Transformer_Feasibility_CN.pdf"
    doc.write_pdf(pdf)
    print(f"Rendered {len(doc.pages)} pages, {pdf.stat().st_size:,} bytes")


if __name__=="__main__":
    main()
