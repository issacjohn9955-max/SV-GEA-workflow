"""Render the optimization figures and Chinese report from completed runs."""
import json
from pathlib import Path
import subprocess
import sys

import numpy as np
from weasyprint import HTML

ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parent/"figures"))
from style import COLORS, finish, pd, plt

NAMES={"T256_previous":"Previous T256","Donor":"Donor","LD_pair_only":"LD pairs only",
       "LD_small":"LD-T 49k","LD_large":"LD-T 184k","Hybrid_small":"Hybrid 49k","Hybrid_large":"Hybrid 184k"}


def read(name):
    return pd.read_csv(ROOT/"results"/(name+".tsv"),sep="\t")


def plot():
    m=read("metrics").set_index("model")
    ci=read("bootstrap").set_index(["model","metric"])
    op=read("operating_points").query("target=='strict'").set_index("model")
    fig,axes=plt.subplots(2,2,figsize=(8.1,6.0),layout="constrained")
    a,b,c,d=axes.flat
    for i,size in enumerate(("small","large")):
        t=pd.read_csv(ROOT/"logs"/f"{size}.tsv",sep="\t")
        a.plot(t.updates,t.val_ce,"o-",ms=3,color=COLORS[i],label=NAMES["LD_"+size])
    a.set(xlabel="Identical optimizer update budget",ylabel="Validation cross-entropy",title="Locked monitoring masks")
    a.legend(frameon=False)
    ordered=list(NAMES)
    for index,key in enumerate(ordered):
        for target,ax in (("accuracy",b),("nrc",c)):
            row=ci.loc[(key,target)]
            hat=m.loc[key,target]
            color=COLORS[1] if key=="Donor" else COLORS[0]
            ax.plot(np.asarray([row.low,row.high])*100,[index,index],color=color)
            ax.scatter(hat*100,index,color=color,s=23)
        t=op.loc[key]
        d.scatter(t.coverage*100,index,marker="o",s=26,facecolors=COLORS[2] if t.meets_target else "none",
                  edgecolors=COLORS[2])
    for ax,label in ((b,"Test concordance (%)"),(c,"Test NRC (%)"),(d,"Test coverage (%)")):
        ax.set(yticks=range(len(ordered)),yticklabels=[NAMES[k] for k in ordered],xlabel=label)
        ax.invert_yaxis()
    b.set_title("Paired cohort · 95% clustered CI (marginal)")
    c.set_title("Non-reference concordance")
    d.set_title("Strict validation cut · filled if both targets met")
    home=ROOT/"figures"/"optimization"
    home.mkdir(parents=True,exist_ok=True)
    finish(fig,axes.ravel(),home,"ChickenSV · cross-fitted local LD and donor mixture")


def manuscript():
    met=read("metrics").set_index("model")
    op=read("operating_points").query("target=='strict'").set_index("model")
    comparison=read("paired_deltas").set_index(["model","reference","metric"])
    audit=json.loads((ROOT/"results/audit.json").read_text())
    chosen=audit["chosen_hybrid"]
    chosen_diff=comparison.loc[(chosen,"Donor","accuracy")]
    scaling=comparison.loc[("LD_large","LD_small","accuracy")]
    models=[]
    for k,r in met.iterrows():
        models.append(f"| {NAMES[k]} | {r.validation_calibrated_ce:.5f} | {r.accuracy:.2%} | {r.nrc:.2%} | {r.brier:.4f} | {r.site_dosage_r2:.4f} |")
    sizes=[]
    for size in ("small","large"):
        a=json.loads((ROOT/"results"/f"{size}_training.json").read_text())
        sizes.append(f"| {size} | {a['parameters']:,} | {a['updates']:,} | {a['best_epoch']} | "
                     f"{a['wall_seconds']/60:.2f} | {a['peak_rss_mib']:.0f} |")
    points=[]
    def pct(v):
        return "—" if pd.isna(v) else f"{v:.2%}"
    for k,r in op.iterrows():
        points.append(f"| {NAMES[k]} | {r.coverage:.2%} | {pct(r.accuracy)} | {pct(r.nrc)} | {'是' if r.meets_target else '否'} |")
    val_m = "、".join(f"{x:.3f}" for x in audit["hybrid_fit"][chosen.split("_")[-1]])
    prior_scale = audit["hybrid_fit"]["LD_pair_weight"]
    ld_support=read("ld_support").query("mechanism=='structured15'").iloc[0]
    return f"""# 摘要

本轮同时检验两个问题。第一，直接利用从训练鸡估计的**等位基因连锁不平衡（LD）**能否改善上版 Transformer。第二，在相同窗口、训练鸡、遮蔽流和优化步数下，加宽模型能否继续提供收益。

保留上一轮 1,176 只训练鸡、102 只共同验证鸡及 227 只锁定测试鸡，重放 **{audit['validation_masks']:,} 个验证掩码及 {audit['test_masks']:,} 个测试掩码**。上一版 256-SV Transformer 的测试一致率 **{met.loc['T256_previous','accuracy']:.2%}**，新版小档 **{met.loc['LD_small','accuracy']:.2%}**，大档 **{met.loc['LD_large','accuracy']:.2%}**。同条件局部供体 **{met.loc['Donor','accuracy']:.2%}**。按验证损失选中的组合 {NAMES[chosen]} 达 **{met.loc[chosen,'accuracy']:.2%}**，相对供体差 **{100*chosen_diff.delta:+.2f} 个百分点**，配对 95% 区间 **[{100*chosen_diff.lower:+.2f}, {100*chosen_diff.upper:+.2f}]**。

# 1　算法改变与防泄漏

原网络靠遮蔽训练间接学局部遗传依赖。本轮对每个目标 SV，先在 256-SV 窗内以成对已判读 GT 的互信息排序，筛选至多 8 个邻居，最低共同样本数为 80。估计给定目标剂量后的邻居剂量分布，并用 15 个伪计数向邻居边际频率收缩。对参考、杂合和替代纯合分别计算邻居观察值的相对对数似然。邻居自身是 NA、MASK 或 PAD 时，贡献设为零。

训练中把鸡按完整亲缘分量分为三折。每只训练鸡的 LD 表及位点频率由其他两折估计，候选预测不读取该只鸡或其所在亲缘分量的训练标签。验证和测试的 LD 表只用全部训练鸡计算。网络输入同时接收静态位置和 LD 条件特征。固定物理距离注意力偏置，近邻头和全域头共存。取消注意力权重 dropout，使 CPU 可走无梯度掩码的融合内核。残差和前馈层的 dropout 仍为 0.1。两档都采用相同结构与数据流。

另保留一个只有条件 LD 的基线，它把基因型先验加上缩放的邻位点证据。其缩放参数由验证对数损失选为 **{prior_scale:.3f}**。这个基线允许检查收益有多少来自 LD 特征本身。在结构化遮蔽中，**{ld_support.fraction_with_ld:.2%}** 的测试目标能读取至少一个有效 LD 邻居，有效邻居数中位数为 **{ld_support.median_observed_ld_neighbors:.0f}**。组合模型先为供体和 Transformer 各自拟合温度，再按供体置信度四段，用验证集拟合概率混合权重。选中组合的 Transformer 权重依次为 **{val_m}**。最终测试没有用于选择混合权重、工作阈值或检查点。

# 2　受控容量实验

| 规模 | 参数量 | 更新次数 | 最佳轮次 | 训练墙钟 min | 峰值 RSS MiB |
|---|---:|---:|---:|---:|---:|
{chr(10).join(sizes)}

每档训练 9 轮、1,620 步、9,953,280 个窗口槽位。种子、批次、掩码机制、训练鸡和 256-SV 窗口完全相同。两模型各绑定 33 个逻辑 CPU。最佳权重由同一批验证掩码挑选。测试阶段仍使用完整共同验证和测试掩码。

新版大档相对新版小档，测试一致率差 **{100*scaling.delta:+.2f} 个百分点**，配对 95% 区间 **[{100*scaling.lower:+.2f}, {100*scaling.upper:+.2f}]**。本对照只有两个容量点和一个种子，可用于判断这一步放大有没有实测收益，无法拟合稳定的幂律或归纳所有数据规模。新版相对旧版同时改动了 LD 特征、注意力偏置和训练更新次数，因此不能把新旧差值全归给其中某一项。

# 3　配对测试结果

| 模型 | 验证校准 CE | 一致率 | NRC | Brier | 位点均剂量 r² |
|---|---:|---:|---:|---:|---:|
{chr(10).join(models)}

所有结果使用相同鸡、位点和遮蔽机制。NRC 的分母为预测或真实任一侧为非参考的位置，只计精确命中 1 或 2。按亲缘组件重采样 400 次，生成配对区间。外部鸡队列尚未验证，固定的旧测试集合在此前两轮也已用过。概率混合的价值以相同供体对照、测试区间和接纳覆盖衡量。

# 4　严格接纳与科研用途

验证端要求一致率至少 96.9%、NRC 至少 80%，且样本支持达到 200 个接受位置和 30 个非参考并集位置。预先选定最低满足要求的置信度阈值，再在测试上应用。

| 模型 | 测试接纳覆盖 | 接纳一致率 | 接纳 NRC | 测试达到双目标 |
|---|---:|---:|---:|---|
{chr(10).join(points)}

以上是有观察真值的人为遮蔽实验。真实缺失分型的准确率需用额外测序或技术重复验证。本轮分析直接针对 SV 填充，正式 GEA 中的结构校正、显著性校准与空间外推需要单独试验。

# 图 O1　模型容量、配对比较和覆盖

<div class="plate">

![Cross-fitted LD optimization](../figures/optimization/optimization.svg)

**英文说明。** Matched training updates, held-out concordance and NRC, and test coverage from validation-selected operating points. Bars are marginal 95% kinship-component intervals. The paired intervals are separately given in the result table.

</div>

# 5　复现

训练入口为 optimize/run.sh，固定配方在 optimize/configs/ld.json。原面板、上一轮评估和本轮的样本顺序均经过哈希绑定。两种恢复检查点含优化器和随机状态。最佳权重、统一评估表和完整逐轮日志可独立校验。重新生成文稿和图片可执行 bash optimize/build_report.sh。公开文件没有逐个体数据。
"""


def main():
    plot()
    source=ROOT/"reports"/"optimization_CN.md"
    source.write_text(manuscript(),encoding="utf-8")
    html=subprocess.run(["pandoc","--from=markdown+raw_html","--to=html5","--standalone","--toc","--toc-depth=1",
                          "--metadata=pagetitle:ChickenSV Transformer optimization","--metadata=lang:zh-CN"],
                        input=source.read_text(),text=True,capture_output=True,check=True).stdout
    cover="""<section class="cover"><h1>ChickenSV-Transformer<br>局部 LD 优化</h1>
<p>同一 256-SV 窗口的容量对照</p><p>训练折交叉拟合 · 同条件供体对照</p></section>"""
    html=html.replace('<nav id="TOC"',cover+'\n<h2>目录</h2>\n<nav id="TOC"',1)
    html=html.replace("</nav>","</nav><main>",1).replace("</body>","</main></body>",1)
    css=ROOT.parent/"reports"/"report.css"
    html=html.replace("</head>",f'<link rel="stylesheet" href="{css.as_uri()}"></head>',1)
    doc=HTML(string=html,base_url=str(source.parent)+"/").render()
    file=ROOT/"ChickenSV_Transformer_Optimization_CN.pdf"
    doc.write_pdf(file)
    print(f"Rendered {len(doc.pages)} pages, {file.stat().st_size:,} bytes")


if __name__=="__main__":
    main()
