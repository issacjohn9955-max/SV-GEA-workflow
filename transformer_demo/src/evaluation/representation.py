"""Frozen representations and predeclared attention/LD diagnostics."""
import argparse

import numpy as np
import pandas as pd
import torch
from scipy.stats import spearmanr
from sklearn.decomposition import PCA
from sklearn.metrics import f1_score
from sklearn.neighbors import NearestCentroid
from threadpoolctl import threadpool_limits

from src.common import CFG, NA, PRIVATE, REPORTS, RESULTS, load_panel, log
from src.data.sequence import Sequences
from src.evaluation.benchmark import load_model
from src.training.train import configure, split_indices


def genotype_pc(gt, train, k=10):
    working = gt.astype("f")
    working[gt == NA] = np.nan
    n = np.isfinite(working[train]).sum(0)
    mean = np.nansum(working[train],axis=0)/np.maximum(n,1)
    p = mean/2
    selected = (p >= .01) & (p <= .99)
    x = np.where(gt[:,selected] == NA,mean[selected],working[:,selected])
    x = (x - mean[selected])/np.sqrt(2*p[selected]*(1-p[selected]))
    pca = PCA(n_components=k, svd_solver="randomized", random_state=CFG["seed"])
    return pca.fit(x[train]).transform(x), pca.explained_variance_ratio_


def encode(model, seq, panel, device, sv_samples=None):
    values = np.empty((len(seq.gt), len(seq.windows), CFG["hidden"]),dtype="f")
    out = (np.empty((len(sv_samples),seq.gt.shape[1],CFG["hidden"]),dtype=np.float16)
           if sv_samples is not None else None)
    row_to_index = np.full(len(seq.gt),-1)
    if sv_samples is not None:
        row_to_index[sv_samples] = np.arange(len(sv_samples))
    with torch.inference_mode():
        for w, sites in enumerate(seq.windows):
            valid = sites >= 0
            for start in range(0, len(seq.gt), 2*CFG["batch"]):
                sample = np.arange(start, min(len(seq.gt),start+2*CFG["batch"]))
                window = np.full(len(sample),w)
                data, meta = seq.tensors(seq.g[sample,w],window,device)
                _, hidden, pooled, _ = model(data,meta)
                values[sample,w] = pooled.numpy()
                if out is not None:
                    row = row_to_index[sample]
                    include = row >= 0
                    out[row[include,None], sites[None,valid],:] = hidden.numpy()[include][:,valid].astype(np.float16)
    chr_ids = panel["chrom"][seq.windows[:,0]]
    window_weights = (seq.windows >= 0).sum(1)
    chromosomes = np.stack([np.average(values[:,chr_ids==ch],axis=1,weights=window_weights[chr_ids==ch])
                            for ch in np.unique(chr_ids)],axis=1)
    individual = chromosomes.mean(1)
    return values, chromosomes, individual, out


def aggregate_coords(coords, training, test, labels, method):
    # Bins are defined on the training range, and the outer bins catch test outliers.
    low, high = np.quantile(coords[training],[.005,.995],axis=0)
    width = (high-low)/14
    x = np.clip(np.floor((coords[test]-low)/width),0,13).astype(int)
    rows = []
    for label in np.unique(labels[test]):
        group = x[labels[test]==label]
        u,n = np.unique(group,axis=0,return_counts=True)
        for cell,count in zip(u,n,strict=True):
            if count >= 3:
                center = low+(cell+.5)*width
                rows.append(dict(method=method,population=label,pc1=center[0],pc2=center[1],n=int(count)))
    return rows


def ld_matrix(g):
    k = (g < NA).astype("d")
    x = np.where(g < NA,g,0).astype("d")
    n = k.T @ k
    s = x.T @ k
    s2 = (x*x).T @ k
    cov = n*(x.T@x)-s*s.T
    v = (n*s2-s*s)
    denom = v*v.T
    return np.divide(cov**2,denom,out=np.full_like(n,np.nan),where=(denom>1e-9)&(n>=20))


def attention_analysis(model,seq,panel,indices,device):
    details, samples, ld_all, attention_all, gaps = [], [], [], [], []
    site_chrom = panel["chrom"][seq.windows[:,0]]
    for chrom in np.unique(site_chrom):
        full = np.flatnonzero((site_chrom==chrom) & (seq.windows>=0).all(1))
        w = full[(len(full)-1)//2]
        sites = seq.windows[w]
        with torch.inference_mode():
            running = None
            for first in range(0,len(indices),CFG["batch"]):
                sample = indices[first:first+CFG["batch"]]
                x,meta = seq.tensors(seq.g[sample,w],np.full(len(sample),w),device)
                att = torch.stack(model(x,meta,capture=True)[3]).sum(1).numpy()
                running = att if running is None else running + att
        average = running/len(indices)
        ld = ld_matrix(seq.gt[indices][:,sites])
        bp = panel["bp"][sites]
        gap = abs(bp[:,None]-bp)
        upper = np.triu(np.isfinite(ld),k=1)
        for layer in range(average.shape[0]):
            for head in range(average.shape[1]):
                a = average[layer,head]
                def symmetric(a):
                    return (a+a.T)/2
                val = symmetric(a)[upper]
                details.append(dict(chromosome=int(chrom),window=int(w),layer=layer+1,head=head+1,
                                    pairs=int(upper.sum()),rho_ld=spearmanr(val,ld[upper]).statistic,
                                    rho_distance=spearmanr(val,gap[upper]).statistic))
        a = average.mean(axis=(0,1))
        samples.append(dict(chromosome=int(chrom),window=int(w),min_bp=int(bp.min()),max_bp=int(bp.max()),birds=len(indices)))
        attention_all.append(average)
        ld_all.append(ld)
        gaps.append(gap)
    pd.DataFrame(samples).to_csv(RESULTS / "attention_windows.tsv",sep="\t",index=False)
    pd.DataFrame(details).to_csv(RESULTS / "attention_correlations.tsv",sep="\t",index=False)
    np.savez_compressed(RESULTS / "attention_matrices.npz",weights=np.asarray(attention_all),ld=np.asarray(ld_all),distance=np.asarray(gaps))


def representation(mode):
    device = configure()
    panel = load_panel()
    train, valid, test = split_indices(panel,mode)
    seq = Sequences(panel,train)
    t = load_model(mode,"T1",device)
    r = load_model(mode,"T1",device,trained=False)
    with threadpool_limits(limits=4,user_api="blas"):
        g, explained = genotype_pc(seq.gt,train)
    summary = {"gt_pca":g}
    for name, model in (("random",r),("pretrained",t)):
        ww, cc, individual, sv = encode(model,seq,panel,device,test if mode=="main" and name=="pretrained" else None)
        summary[name] = individual
        if mode == "main":
            np.savez_compressed(PRIVATE/f"{name}_representations.npz",window=ww,chromosome=cc,individual=individual,
                                sv_sample_index=test if sv is not None else np.empty(0,dtype=int))
            if sv is not None:
                np.save(PRIVATE/"pretrained_sv_test_float16.npy",sv)
    np.savez_compressed(PRIVATE/f"{mode}_features.npz",**summary)
    log(f"{mode} genotype PCA and frozen representations saved")
    if mode != "main":
        return
    point_rows, diagnostic = [], []
    missing = (seq.gt==NA).mean(1)
    labels = panel["population"]
    comparisons = pd.DataFrame({"sample_index":np.arange(len(seq.gt)),"split":panel["split"],"population":labels,"missing":missing})
    for name, x in summary.items():
        if name=="gt_pca":
            pc = x[:,:5]
        else:
            pc = PCA(n_components=5,random_state=CFG["seed"]).fit(x[train]).transform(x)
        point_rows.extend(aggregate_coords(pc[:,:2],train,test,labels,name))
        for component in range(5):
            comparisons[f"{name}_pc{component+1}"]=pc[:,component]
            r_pc = [spearmanr(pc[test,component],g[test,j]).statistic for j in range(5)]
            diagnostic.append(dict(method=name,PC=component+1,rho_missing=spearmanr(pc[test,component],missing[test]).statistic,
                                   max_abs_rho_genotype_pc=float(np.max(np.abs(r_pc)))))
        classifier = NearestCentroid().fit(pc[train],labels[train])
        y = classifier.predict(pc[test])
        diagnostic[-5]["nearest_centroid_macro_f1"] = f1_score(labels[test],y,average="macro",zero_division=0)
    comparisons.to_csv(PRIVATE/"representation_individual_scores.tsv",sep="\t",index=False)
    pd.DataFrame(point_rows).to_csv(RESULTS/"representation_binned.tsv",sep="\t",index=False)
    pd.DataFrame(diagnostic).to_csv(RESULTS/"representation_diagnostics.tsv",sep="\t",index=False)
    pd.DataFrame({"PC":np.arange(1,len(explained)+1),"explained":explained}).to_csv(RESULTS/"genotype_pca_pve.tsv",sep="\t",index=False)
    attention_analysis(t,seq,panel,test,device)
    frame = pd.DataFrame(diagnostic).dropna(subset=["nearest_centroid_macro_f1"])
    score = "，".join(f"{r.method} {r.nearest_centroid_macro_f1:.3f}" for r in frame.itertuples())
    att = pd.read_csv(RESULTS/"attention_correlations.tsv",sep="\t")
    (REPORTS/"05_genomic_representation.md").write_text(f"""# 05　遗传表征与 Attention/LD

在原始观察 GT 上冻结编码器。每个 SV 的最后一层隐向量有 {CFG['hidden']} 维，测试鸡逐 SV 张量存于服务端。每窗对有效位点取均值，同染色体按窗口有效长度加权，再对四条染色体等权平均得到个体向量。尾部 PAD 不参与池化。也保存随机初始化编码器的窗口、染色体与个体表示。随机模型和预训练模型共享相同特征及训练折位点先验。

基因型 PCA 先用训练均值填补，再用训练 p 计算 √(2p(1−p)) 标准化，剔除训练 MAF < 1% 的列，PCA 也在训练个体拟合。编码器表征降维同样只在训练拟合。测试集的二维图为分群的匿名聚合格点，人数少于 3 的格点省略。群体标签用于着色和事后诊断。
以前 5 个坐标作训练质心分类，{len(test)} 只测试鸡的探索性 macro-F1 为 {score}。该练习受四类样本数差异影响，另比较测试坐标与训练定义的基因型 PC、原始缺失率的 Spearman 相关。空间预测价值由下一阶段独立评估。

## Attention 和遗传依赖

对每条染色体固定选择完整窗口列表的较低中位窗口。使用未人工遮蔽的独立测试鸡，保存所有层、所有头的样本均值。LD 用同一窗口、同一批鸡的成对原始观测剂量 Pearson 相关平方计算，至少 20 只双方均已判读。图示采用 Chr22 和全部头层均值。关联计算将双方向 attention 平均，在有效无对角位点对上报 Spearman。跨窗口、层和头，attention 与 LD 的 ρ 范围 {att.rho_ld.min():.3f} 至 {att.rho_ld.max():.3f}，与物理距离的范围 {att.rho_distance.min():.3f} 至 {att.rho_distance.max():.3f}。
位点对共享位点和个体，相关性是描述性诊断。物理距离、群体结构、频率和技术缺失均能影响两类矩阵，因此不能从 attention 权重推出遗传互作或功能机制。
""",encoding="utf-8")


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("mode",choices=["main","fold0","fold1","fold2"])
    representation(parser.parse_args().mode)
