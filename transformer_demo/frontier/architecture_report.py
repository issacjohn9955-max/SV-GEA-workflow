"""Matched architecture and training-cohort analysis for the CPU pilot report."""
import numpy as np
import pandas as pd

from .settings import ROOT,SPEC

R=ROOT/"results"
ARMS=(("attention","half"),("attention","full"),("cnn","half"),("cnn","full"))


def read_reps(fold,family,amount):
    identifier=f"arch_f{fold}_{family}_{amount}"
    return pd.read_csv(R/f"{identifier}_simulation_replicates.tsv",sep="\t")


def summarize():
    results=[]
    comparisons=[]
    random=np.random.default_rng(SPEC["seed"]+1990)
    for fold in (0,1):
        archived={f"{a}_{b}":read_reps(fold,a,b) for a,b in ARMS}
        for key,table in archived.items():
            for method in ("PC5","PC5_LOCO_resid","PC2_LOCO_resid"):
                q=table[(table.effect==.95)&(table.model==method)]
                results.append(dict(fold=fold,arm=key,model=method,simulations=len(q),fdr=q.false_discovery_fraction.mean(),
                                    power=q.power.mean(),coverage=q.ci_coverage.mean()))
        contrasts={
            "data_attention":(("attention_full","PC2_LOCO_resid"),("attention_half","PC2_LOCO_resid")),
            "data_cnn":(("cnn_full","PC2_LOCO_resid"),("cnn_half","PC2_LOCO_resid")),
            "architecture_full":(("cnn_full","PC2_LOCO_resid"),("attention_full","PC2_LOCO_resid")),
            "architecture_half":(("cnn_half","PC2_LOCO_resid"),("attention_half","PC2_LOCO_resid")),
            "equal_df_CNN_vs_PC5":(("cnn_full","PC2_LOCO_resid"),("attention_full","PC5")),
            "equal_df_attention_vs_PC5":(("attention_full","PC2_LOCO_resid"),("attention_full","PC5")),
            "extra_df_CNN_vs_PC5":(("cnn_full","PC5_LOCO_resid"),("attention_full","PC5")),
            "extra_df_attention_vs_PC5":(("attention_full","PC5_LOCO_resid"),("attention_full","PC5")),
        }
        for key,by in contrasts.items():
            a,b=[archived[arm].query("effect==0.95 and model==@method").set_index(["scale_km","replicate"]).sort_index()
                 for arm,method in by]
            assert a.index.equals(b.index) and len(a)==400
            for metric in ("power","false_discovery_fraction"):
                diff=(a[metric]-b[metric]).to_numpy()
                boot=diff[random.integers(len(diff),size=(1000,len(diff)))].mean(1)
                lo,hi=np.quantile(boot,[.025,.975])
                comparisons.append(dict(fold=fold,comparison=key,metric=metric,delta=diff.mean(),low=lo,high=hi))
    total=pd.DataFrame(results)
    effects=pd.DataFrame(comparisons)
    total.to_csv(R/"architecture_summary.tsv",sep="\t",index=False)
    effects.to_csv(R/"architecture_contrasts.tsv",sep="\t",index=False)
    return total,effects


GUIDE="""# 附录　神经网络架构导读

## 一、主干怎样读取信息

**MLP（多层感知机）**把输入列经过几次线性变换和非线性函数。用在 SV 上，可以把每个位点的训练频率、已读邻居信息、缺失率和供体概率交给一个小网络。它适合作为最简单可解释的学习对照，长程关系如何进入输入由特征设计决定。

**CNN（卷积神经网络）**在相邻位置滑动共享的小滤波器。一个滤波器可以在不同位置识别类似的剂量组合。空洞卷积间隔取位置，使多层网络即使不对所有标记两两计算，也能覆盖较长范围。我们实际测试的是三层空洞残差 CNN，扩张率为 1、2、4。对鸡 SV，同样三个标记的物理距离可能相差几个数量级，因此 CNN 仍要读 bp、位点间隔与显式 LD 特征。长卷积也可扩展到连续序列，例如 HyenaDNA。连续 DNA 的性能不能外推到鸡群体剂量任务。 [空洞卷积示例 WaveNet](https://arxiv.org/abs/1609.03499) · [HyenaDNA](https://arxiv.org/abs/2306.15794)

**Transformer**通过自注意力为当前位点动态寻找值得参考的其他位点。举例，目标位点可能在一只鸡中依赖左边某个标记，在另一只鸡中更多依赖右边的组合。窗口长度为 W 时，密集注意力每头计算 W² 个位置分数。短窗可以控制成本，较长上下文需要分块或稀疏化。它不会自动区分物理距离和连锁依赖，两项均可作为结构先验。 [Transformer 原始论文](https://arxiv.org/abs/1706.03762)

**RNN（循环神经网络）**依次读取序列并不断更新状态。LSTM、GRU 加入记忆门控。若双向使用，可以同时读某缺口左边和右边。顺序计算使长序列并行训练不如 CNN 方便。**SSM（状态空间模型）**也用状态传递信息，S4、Mamba 等通过结构化或输入依赖的状态更新高效处理长序列。如果未来要跨成千上万标记，双向 SSM 值得比较。对目前 256 个 SV 的任务，它的主要计算优势可能有限。 [LSTM](https://doi.org/10.1162/neco.1997.9.8.1735) · [Mamba](https://arxiv.org/abs/2312.00752)

**GNN（图神经网络）**沿图的边传递信息。可以把 SV 当作节点，把训练折估计的高 LD 关系当作边。它能直接连接物理上隔得较远但统计上相关的位点，是本项目后续值得优先试的另一种主干。建图只能使用训练折，还要检查图边在不同品种是否稳定；否则模型可能学到祖源或测序批次。 [图卷积网络](https://arxiv.org/abs/1609.02907)

**树模型和统计学习**也需要保留强对照。梯度提升树可以对频率、结构变异长度、缺失、局部 LD 和供体概率分段建模。它对表格化特征很实用。GEA 的 PCA、混合模型与 LFMM2 更直接地处理群体结构和显著性推断。即使深度模型的预测误差较低，仍需单独验证关联检验的 FDR 与功效。 [XGBoost](https://arxiv.org/abs/1603.02754) · [LFMM2](https://academic.oup.com/mbe/article/36/4/852/5290100)

## 二、MoE 怎样组合专家

**MoE（专家混合）**是一种网络组件。路由器根据输入，为若干专家分配权重，或者只激活最相关的一两个。专家可以是小 MLP、CNN 模块或注意力模块。参数总量与每个样本真正激活的参数量可以不同，这有助于把大模型容量分配到不同问题。我们已经测试的供体概率混合是简单的验证集拟合软组合。真正的端到端 MoE 通常会在训练中联合学习路由及专家。 [Switch Transformer](https://arxiv.org/abs/2101.03961)

例如可以固定三个小专家，分别处理供体高一致性场景、显式 LD 丰富的场景及缺失集中的场景。路由依据只看验证前已存在的证据，例如局部观察标记数、训练折估计的 LD 强度、供体分歧和质量字段。不能让群体标签或空间环境取代真正的局部遗传证据。每个专家都需要足够多的独立样本，尤其是低频非参考型、稀有品种和特殊缺失段。当前先测小的软混合有明确理由，规模很大的稀疏 MoE 还没有足够的数据分层证据作为优先项。

## 三、模型架构、训练目标和任务要分开

自编码器用一个编码器和解码器恢复输入；掩码预训练把一部分已知输入藏起来再恢复。扩散是逐步去噪生成的方法，常用 CNN 或 Transformer 做去噪器。这些思想可以跨主干使用。我们的模型用掩码 GT 恢复学习局部依赖。对 GEA，最重要的检验是表征能否压低结构混杂且保留注入环境效应。一个更善于填充的模型也可能更善于重新编码缺失或亲缘，故需要为这两个用途设不同的评价目标。
"""


def addendum():
    a,comp=summarize()
    rows=[]
    for fold,t in a.groupby("fold"):
        base=t[(t.arm=="attention_full")&(t.model=="PC5")].iloc[0]
        rows.append(f"| {fold} | PC5 | — | {base.fdr:.2%} | {base.power:.2%} |")
        for arch in ("attention","cnn"):
            for amount in ("half","full"):
                row=t[(t.arm==f"{arch}_{amount}")&(t.model=="PC2_LOCO_resid")].iloc[0]
                rows.append(f"| {fold} | {arch} + LOCO | {amount} | {row.fdr:.2%} | {row.power:.2%} |")
    text="\n".join(rows)
    changes=[]
    for fold,t in comp[comp.metric=="power"].groupby("fold"):
        for key in ("data_attention","data_cnn","architecture_full","equal_df_CNN_vs_PC5"):
            d=t[t.comparison==key].iloc[0]
            changes.append(f"| {fold} | {key} | {100*d.delta:+.2f} | [{100*d.low:+.2f}, {100*d.high:+.2f}] |")
    paired="\n".join(changes)
    return f"""# 5　诊断实验：训练个体数和网络主干

用相同的训练步数（360）、256-SV 窗口、交叉拟合 LD 输入和真实组层剂量，比较 Transformer 与局部 CNN。每种网络在两折分别用一半或全部训练鸡。半量鸡只按完整亲缘分量抽取；两折分别为 408/816 和 397/794 只。正式候选 Chr22 完全排除在表示学习之外。每折四种学习模型的传统 PC5 都用相同的该折全部训练鸡拟合。这样改变学习模型数据量时，传统对照和注入效应仍可配对。

加入三个嵌入协变量会占用自由度。所以下表使用 **PC2 + 三个缺失率残差化 LOCO 轴** 与 **PC5** 比较，二者协变量数量相等。表格为效应 0.95、两个空间尺度各 200 次的平均；每种架构和样本量仍只用一个训练种子。补充统计保留只增加协变量的对照。

| 折 | 校正 | 训练鸡规模 | 平均 FDR | 功效 |
|---:|---|---|---:|---:|
{text}

| 折 | 配对对照 | 功效差（百分点） | 95% 蒙特卡洛区间 |
|---:|---|---:|---:|
{paired}

data 表示全部训练鸡相对半量；architecture 表示 CNN 相对使用全部训练鸡的 Transformer；equal_df 表示相同协变量数相对 PC5。区间仅反映同一批真实组和既定模拟过程中的重复波动，没有考虑模型重训、未见品种和新地理区域。两个因素若在两折方向不同，现有数据不能将瓶颈单独归于数据量或架构。可以优先排查表示目标与 GEA 推断之间的偏差，并继续用正式 PC5 + LFMM2 K10 规格和新的盲法队列做验证。

""" + GUIDE
