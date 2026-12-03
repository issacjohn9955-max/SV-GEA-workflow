"""Render Fig. 2–5 multi-environment diagnostics with explicit analysis scope."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import dendrogram

from run import MODEL, sha

PALETTE=["#1e5674","#168079","#b26239","#874264","#756866"]
plt.rcParams.update({"font.size":9,"svg.fonttype":"none","pdf.fonttype":42,"axes.spines.top":False,
                     "axes.spines.right":False,"figure.dpi":120})


def read(path, **kw):
    return pd.read_csv(path,sep="\t",**kw)


def save(fig,name,out):
    for ext in ("pdf","svg","png"):
        fig.savefig(out/f"{name}.{ext}",dpi=240,bbox_inches="tight",facecolor="white")
    plt.close(fig)


def heat(ax,matrix,title,limits,cmap="RdBu_r"):
    image=ax.imshow(matrix,aspect="auto",vmin=limits[0],vmax=limits[1],cmap=cmap)
    ax.set(xticks=np.arange(matrix.shape[1]),xticklabels=matrix.columns,
           yticks=np.arange(len(matrix)),yticklabels=matrix.index,title=title)
    ax.tick_params(axis="x",labelrotation=60)
    return image


def environment_figures(environ,out):
    meta=read(environ/"variables.tsv",index_col="environment")
    corr=read(environ/"spearman.tsv",index_col=0)
    tree=read(environ/"clustering.tsv").to_numpy()
    fig,ax=plt.subplots(figsize=(12,4.2),layout="constrained")
    info=dendrogram(tree,labels=list(corr.index),leaf_rotation=60,ax=ax,leaf_font_size=8,color_threshold=.2)
    ax.axhline(.2,ls="--",color=".45"); ax.set(ylabel="1 − |Spearman ρ|",title="Environment correlation clusters • 84 groups")
    order=info["ivl"]
    save(fig,"Fig2_environment_clusters",out)
    fig,axs=plt.subplots(1,2,figsize=(16,9.5),layout="constrained",gridspec_kw={"width_ratios":[1.45,1]})
    pear=read(environ/"pearson.tsv",index_col=0)
    pc=read(environ/"pc_pearson.tsv",index_col=0)
    composite=pd.DataFrame(np.where(np.tril(np.ones(corr.shape),-1).astype(bool),corr.loc[order,order],pear.loc[order,order]),
                           index=order,columns=order)
    im=heat(axs[0],composite,"Climate correlation • Pearson above / Spearman below",(-1,1))
    heat(axs[1],pc.loc[order],"Environment vs genetic PCs • Pearson r",(-1,1))
    fig.colorbar(im,ax=axs.ravel().tolist(),shrink=.54,label="Correlation")
    save(fig,"Fig2_environment_correlations",out)
    groups=read(environ/"groups.tsv",index_col="group")
    env=groups[order]
    standardized=(env-env.mean())/env.std()
    fig,axs=plt.subplots(1,2,figsize=(15,9.5),layout="constrained")
    axs[0].boxplot(standardized.to_numpy(),tick_labels=order,orientation="horizontal",showfliers=True,patch_artist=True,
                   boxprops={"facecolor":"#aacfc9"},flierprops={"markersize":2})
    axs[0].set(xlabel="Across-group SD",title="Observed environment distributions")
    coords=read(environ/"environment_pca.tsv",index_col=0)
    pve=read(environ/"environment_pve.tsv").pve
    axs[1].scatter(coords.PC1,coords.PC2,c=groups.loc[coords.index,"lat"],cmap="coolwarm",s=25)
    axs[1].set(xlabel=f"PC1 ({pve.iloc[0]:.1%})",ylabel=f"PC2 ({pve.iloc[1]:.1%})",title="PCA of 35 inputs • color indicates latitude")
    save(fig,"Fig2_environment_distribution_pca",out)
    return order


def parameter_figures(combined,order,out):
    diag=read(combined/"pc_k_diagnostics.tsv")
    diag["spec"]=[f"PC{p} K{k}" for p,k in zip(diag.pc,diag.k)]
    cols=["PC5 K0","PC5 K8","PC5 K10","PC5 K18","PC5 K20","PC5 K22","PC10 K20"]
    fig,axs=plt.subplots(1,3,figsize=(15,10),layout="constrained",sharey=True)
    for ax,(key,label) in zip(axs,[("nominal_null_p05","Null rate at nominal P ≤ .05"),
                                  ("complete_mixed_fdr","Mixed BH FDR"),
                                  ("strong_power","Power at 0.85 residual SD")]):
        table=diag.pivot(index="environment",columns="spec",values=key).loc[order,cols]
        upper=1 if key=="strong_power" else max(.10,float(table.max().max()))
        im=heat(ax,table,label,(0,upper),"viridis")
        ax.axvspan(3.5,4.5,fill=False,edgecolor="white",lw=1.3)
        fig.colorbar(im,ax=ax,shrink=.7)
    fig.suptitle("Fixed-climate validation • 84 replicates × 384 simulated ALT per environment")
    save(fig,"environment_by_pc_k",out)
    qq=read(combined/"qq_points.tsv.gz").query("pc == 5 and k == 20")
    methods=[MODEL,"LFMM2_derived_OLS","LFMM2_derived_GC","LFMM2_CR2","LFMM2_spatial_500"]
    fig,axs=plt.subplots(7,5,figsize=(14,15),sharex=True,sharey=True,layout="constrained")
    for ax,env in zip(axs.flat,order):
        for method,color in zip(methods,PALETTE):
            d=qq[qq.environment.eq(env)&qq.method.eq(method)]
            ax.plot(-np.log10(d.expected_p),-np.log10(d.observed_p),color=color,lw=.85,label=method)
        ax.plot([0,3],[0,3],":",color=".35")
        ax.set_title(env)
    axs.flat[0].legend(fontsize=5)
    fig.supxlabel("Expected −log₁₀ P"); fig.supylabel("Observed −log₁₀ P")
    fig.suptitle("QQ diagnostics • exploratory tests on observed genotypes")
    save(fig,"environment_qq",out)


def association_figures(combined,environ,out):
    info=json.loads((combined/"manifest.json").read_text())
    if sha(combined/"associations.tsv.gz")!=info["outputs_sha256"]["associations.tsv.gz"]:
        raise ValueError("Association render input checksum mismatch")
    data=read(combined/"associations.tsv.gz",dtype={"chrom":str})
    if not data.scope.eq(info["scope"]).all():
        raise ValueError("Association scope differs from release manifest")
    main=data.query("method == @MODEL and pc == 5 and k == 20").copy()
    chosen=["bio1","bio15","wind_coldest","vapr_driest"]
    catalog=main[["chrom","position"]].drop_duplicates()
    spans=catalog.groupby("chrom").position.max().sort_index(key=lambda x:x.astype(int))
    start=dict(zip(spans.index,np.r_[0,spans.cumsum().to_numpy()[:-1]]))
    chart=main[main.environment.isin(chosen)].copy()
    chart["position_concat"]=chart.position+chart.chrom.map(start)
    fig,axs=plt.subplots(2,2,figsize=(13,6.5),layout="constrained")
    for env,ax in zip(chosen,axs.flat):
        one=chart[chart.environment.eq(env)]
        for i,(chrom,part) in enumerate(one.groupby("chrom",sort=False)):
            ax.scatter(part.position_concat/1e6,-np.log10(part.p),s=8,color=PALETTE[i%len(PALETTE)],alpha=.78)
        ax.set(title=env,ylabel="−log₁₀ diagnostic P",xticks=[(start[c]+v/2)/1e6 for c,v in spans.items()],
               xticklabels=spans.index)
    fig.suptitle(f"Multi-environment Manhattan • {info['scope']} • model PC5/K20")
    save(fig,"Fig3_multi_environment_manhattan",out)
    fig,ax=plt.subplots(figsize=(9,9),subplot_kw={"projection":"polar"},layout="constrained")
    end=spans.sum()
    for i,env in enumerate(chosen):
        one=chart[chart.environment.eq(env)]
        angle=2*np.pi*one.position_concat/end
        radial=.46+i*.15+.12*np.clip(-np.log10(one.p),0,6)/6
        ax.scatter(angle,radial,color=PALETTE[i],s=7,alpha=.8,label=env)
        a=np.linspace(0,2*np.pi,180)
        ax.plot(a,np.full(len(a),.46+i*.15),color=".82",lw=.5)
    ax.set(xticks=[2*np.pi*(start[c]+v/2)/end for c,v in spans.items()],xticklabels=[f"Chr {c}" for c in spans.index],
           yticks=[],ylim=(0,1.13),title=f"Circular layout preview • {info['scope']}")
    ax.legend(loc="lower right",bbox_to_anchor=(1.18,.01),frameon=False)
    save(fig,"Fig3_circular_layout_preview",out)
    # A deterministic high-priority pilot example chosen for illustration only.
    focal=main.sort_values(["p","locus","environment"]).iloc[0]
    corr=read(environ/"spearman.tsv",index_col=0)
    order=(abs(corr[focal.environment]).sort_values(ascending=False).drop(focal.environment).head(8).index)
    envs=[focal.environment,*order]
    candidate=data[data.locus.eq(focal.locus)&data.method.eq(MODEL)&data.environment.isin(envs)]
    fig,ax=plt.subplots(figsize=(9,5),layout="constrained")
    for j,(pc,k) in enumerate(((5,18),(5,20),(5,22),(10,20))):
        a=candidate[candidate.pc.eq(pc)&candidate.k.eq(k)].set_index("environment").reindex(envs)
        y=np.arange(len(envs))+(j-1.5)*.16
        ax.errorbar(a.beta,y,xerr=np.vstack((a.beta-a.ci95_lo,a.ci95_hi-a.beta)),fmt="o",ms=3,
                    color=PALETTE[j],label=f"PC{pc}/K{k}",alpha=.9)
    ax.axvline(0,color=".45",lw=.7); ax.set(yticks=np.arange(len(envs)),yticklabels=envs,
       xlabel="ALT dosage change per environment SD (diagnostic 95% intervals)",
       title=f"{focal.locus} • correlated environment pilot profile")
    ax.invert_yaxis(); ax.legend(frameon=False,fontsize=8)
    save(fig,"Fig4_candidate_robustness_preview",out)
    shortlist=main.sort_values(["p","locus"]).drop_duplicates("locus").head(14).locus
    pivot=main[main.locus.isin(shortlist)].pivot(index="locus",columns="environment",values="p").reindex(shortlist)
    pivot=-np.log10(pivot.clip(lower=1e-300))
    fig,ax=plt.subplots(figsize=(13,6),layout="constrained")
    im=heat(ax,pivot,"Fig. 3 pilot evidence • ALT × environment",(0,float(pivot.max().max())),"magma")
    fig.colorbar(im,ax=ax,label="−log₁₀ diagnostic P")
    save(fig,"Fig3_evidence_matrix_preview",out)


def prediction_figure(metrics,out):
    d=read(metrics).pivot(index="environment",columns="model",values="skill_vs_mean")
    fig,ax=plt.subplots(figsize=(11,5),layout="constrained")
    values=d.to_numpy()
    im=heat(ax,d,"Fig. 5 Chr1 pilot • 34 outer spatial holdouts",(min(-.3,values.min()),max(.3,values.max())))
    fig.colorbar(im,ax=ax,label="Skill relative to training-mean baseline")
    save(fig,"Fig5_expanded_prediction_pilot",out)


def flow(out):
    fig,ax=plt.subplots(figsize=(12,2.9),layout="constrained")
    ax.axis("off")
    labels=[("1","Exploratory","Provenance + diagnostic P"),("2","Calibrated statistics","Independent simulation + PC/K"),
            ("3","Robust candidate","Missingness + spatial checks"),("4","Independent evidence","New cohort, reads or experiment")]
    for i,(number,name,note) in enumerate(labels):
        x=.02+i*.25
        ax.add_patch(plt.Rectangle((x,.30),.218,.51,color=PALETTE[i],transform=ax.transAxes))
        ax.text(x+.012,.67,f"{number}  {name}",color="white",weight="bold",transform=ax.transAxes)
        ax.text(x+.012,.48,note,color="white",transform=ax.transAxes,fontsize=8)
        if i<3:
            ax.annotate("",xy=(x+.248,.55),xytext=(x+.221,.55),xycoords=ax.transAxes,
                        arrowprops={"arrowstyle":"->","color":".3"})
    save(fig,"candidate_evidence_flow",out)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("combined","environment","output"):
        p.add_argument(f"--{name}",type=Path,required=True)
    p.add_argument("--prediction",type=Path)
    a=p.parse_args()
    a.output.mkdir(parents=True,exist_ok=True)
    order=environment_figures(a.environment,a.output)
    if (a.combined/"pc_k_diagnostics.tsv").exists():
        parameter_figures(a.combined,order,a.output)
    association_figures(a.combined,a.environment,a.output)
    if a.prediction:
        prediction_figure(a.prediction,a.output)
    flow(a.output)


if __name__=="__main__":
    main()
