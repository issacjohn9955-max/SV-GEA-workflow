"""Render scoped Fig. 1–5 bundles using the frozen release result interface."""
import importlib.util
import json
from pathlib import Path
import shutil

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from release_common import INPUTS, ROOT, engine
from results_stage import read_tsv

spec=importlib.util.spec_from_file_location("expanded_plot",ROOT/"multi_environment/render.py")
expanded=importlib.util.module_from_spec(spec)
spec.loader.exec_module(expanded)


def save(fig,folder,name):
    for mode in ("paper","ppt"):
        dest=folder/mode
        dest.mkdir(parents=True,exist_ok=True)
        if mode=="ppt":
            width,height=fig.get_size_inches()
            fig.set_size_inches(max(width,11),max(height,5.5),forward=False)
        for ext in ("pdf","svg","png"):
            fig.savefig(dest/f"{name}.{ext}",bbox_inches="tight",facecolor="white",dpi=300)
    plt.close(fig)


def fig1(folder):
    source=[
        ROOT/"figures/fig1/output/v2/paper/Fig1A_world",
        ROOT/"figures/fig1/output/v2/paper/Fig1A_china",
        ROOT/"figures/fig1/output/gea/paper/Fig1B_bar/Fig1B_bar",
        ROOT/"figures/fig1/output/gea/paper/Fig1C_bar/Fig1C_bar",
        ROOT/"figures/supplement/parameter_selection/pc_selection/paper/genomewide_pca",
        ROOT/"figures/fig1/output/v2/paper/Fig1E_explained_variance",
    ]
    for mode in ("paper","ppt"):
        (folder/mode).mkdir(parents=True,exist_ok=True)
        for base in source:
            for ext in (".pdf",".svg",".png"):
                f=base.with_suffix(ext)
                if f.is_file():
                    shutil.copyfile(f,folder/mode/f.name)


def fig2(args,cfg,env,folder):
    paper=folder/"paper"
    paper.mkdir(parents=True,exist_ok=True)
    expanded.environment_figures(args.environment,paper)
    for j in range(0,len(cfg["environments"]),9):
        names=cfg["environments"][j:j+9]
        fig,axs=plt.subplots(3,3,figsize=(12,8),sharex=True,sharey=True,layout="constrained")
        for ax in axs.flat:
            ax.set_visible(False)
        for ax,name in zip(axs.flat,names):
            ax.set_visible(True)
            p=ax.scatter(env.lon,env.lat,c=env[name],cmap="viridis",s=16,edgecolor="none")
            ax.set_title(name)
            fig.colorbar(p,ax=ax,shrink=.75)
        fig.suptitle("Frozen environment group point maps • WorldClim 2.1")
        fig.supxlabel("Longitude");fig.supylabel("Latitude")
        save(fig,folder,f"Fig2_maps_{j//9+1}")
    (folder/"ppt").mkdir(exist_ok=True)
    for name in ("Fig2_environment_correlations","Fig2_environment_clusters","Fig2_environment_distribution_pca"):
        for path in paper.glob(name+".*"):
            shutil.copyfile(path,folder/"ppt"/path.name)


def fig3(data,manifest,folder,cfg,args):
    tracks=[e for e in cfg["sensitivity"]["default_environments"] if e in set(data.environment)]
    if not tracks:
        tracks=manifest["environments"][:5]
    contigs=read_tsv(ROOT/"figures/fig3/data/v2/grcg7b_contigs.tsv",dtype={"chrom":str}).set_index("chrom").length
    present=sorted(set(data.chrom),key=int)
    lengths=contigs.loc[present]
    offset=dict(zip(present,np.r_[0,lengths.cumsum().to_numpy()[:-1]]))
    n=len(tracks)
    scope=manifest["scope"]
    fig,panels=plt.subplots(n,1,figsize=(11,max(3,2*n)),sharex=True,squeeze=False,layout="constrained")
    circular,polar=plt.subplots(figsize=(8,8),subplot_kw={"projection":"polar"},layout="constrained")
    polar.set_title(f"Genome layout • {scope}")
    for j,(ax,name) in enumerate(zip(panels.ravel(),tracks)):
        seg=data[data.environment.eq(name)]
        pos=seg.position+seg.chrom.map(offset)
        lp=-np.log10(seg.p.clip(lower=1e-300))
        for i,c in enumerate(present):
            use=seg.chrom.eq(c)
            ax.scatter(pos[use]/1e6,lp[use],s=4,color=expanded.PALETTE[i%5],rasterized=True)
        ax.set_ylabel(name+"\n−log₁₀ P")
        polar.scatter(2*np.pi*pos/lengths.sum(),.3+j*.14+np.minimum(lp,10)/100,s=4,
                      label=name,rasterized=True)
    panels.ravel()[-1].set(xticks=[(offset[c]+lengths[c]/2)/1e6 for c in present],xticklabels=present)
    panels.ravel()[-1].set_xlabel("GRCg7b chromosomes")
    fig.suptitle(f"Marginal PC5/K10 • {scope}")
    save(fig,folder,"Fig3_manhattan")
    polar.set(xticks=[2*np.pi*(offset[c]+lengths[c]/2)/lengths.sum() for c in present],xticklabels=present,
              yticks=[],ylim=(0,1.05))
    polar.legend(loc="lower right",fontsize=8)
    save(circular,folder,"Fig3_circos")
    lead=data.nsmallest(min(160,len(data)),"p").locus.drop_duplicates().head(15)
    matrix=data[data.locus.isin(lead)].pivot(index="locus",columns="environment",values="p").reindex(lead)
    fig,ax=plt.subplots(figsize=(12,5),layout="constrained")
    heat=-np.log10(matrix.clip(lower=1e-300))
    h=expanded.heat(ax,heat,"Observed candidate evidence • diagnostic P",(0,max(1,float(heat.max().max()))),"magma")
    fig.colorbar(h,ax=ax)
    save(fig,folder,"Fig3_evidence_matrix")
    fig,axs=plt.subplots(7,5,figsize=(13,15),layout="constrained",sharex=True,sharey=True)
    for ax in axs.flat:
        ax.set_visible(False)
    for ax,name in zip(axs.flat,manifest["environments"]):
        ax.set_visible(True)
        p=np.sort(data.loc[data.environment.eq(name),"p"])
        q=(np.arange(len(p))+.5)/len(p)
        k=np.unique(np.r_[np.arange(min(20,len(p))),np.linspace(0,max(len(p)-1,0),min(150,len(p)),dtype=int)])
        ax.plot(-np.log10(q[k]),-np.log10(np.clip(p[k],1e-300,1)),lw=.8)
        ax.axline((0,0),slope=1,color=".6",ls=":")
        ax.set_title(name)
    fig.suptitle(f"QQ • exploratory group spatial GLS • {scope}")
    save(fig,folder,"Fig3_QQ")
    multi=args.out/"multivariate"
    if (multi/"complete.json").is_file():
        axes=read_tsv(multi/"rda_site_scores.tsv")
        arrows=read_tsv(multi/"rda_environment_arrows.tsv")
        score=axes.iloc[:,1:3].to_numpy()
        vec=arrows.iloc[:,1:3].to_numpy()
        scale=np.max(abs(score))/max(np.max(abs(vec)),1e-9)*.55
        fig,ax=plt.subplots(figsize=(8,6),layout="constrained")
        ax.scatter(*score.T,s=18,alpha=.55)
        for j,(key,(x,y)) in enumerate(zip(arrows.id,vec*scale)):
            ax.annotate("",xy=(x,y),xytext=(0,0),arrowprops={"arrowstyle":"->","lw":.75})
            ax.annotate(key,(x,y),xytext=(4 if x>=0 else -4,(j%3-1)*7),
                        textcoords="offset points",ha="left" if x>=0 else "right",va="center",fontsize=7)
        ax.set(xlabel="RDA1",ylabel="RDA2",title="Partial RDA • block-permuted conditional pilot")
        save(fig,folder,"Fig3_partial_RDA")
    else:
        (folder/"RDA_pending.txt").write_text("Run the independent multivariate stage to create RDA outputs.\n")


def fig4(args,data,inventory,env,folder):
    primary=data.sort_values("p").iloc[0]
    locus=args.focus_locus or primary.locus
    exposure=args.focus_environment or primary.environment
    rows=inventory[inventory.locus.eq(locus)]
    model=data[data.locus.eq(locus)]
    if len(rows)!=1 or model.empty or exposure not in env:
        raise ValueError("Fig. 4 requires a tested locus and valid focal environment")
    row=rows.iloc[0]
    files=json.loads(INPUTS.read_text())
    get=lambda name:args.data_root/files[name]["target"]
    dose=np.load(get("dosage"),mmap_mode="r")
    audit=read_tsv(get("audit"),dtype={"chrom":str})
    meta=read_tsv(get("individual"),index_col="id")
    idx=int(audit.index[audit.locus.eq(locus)][0])
    y=dose[idx].astype(float)
    _,one=engine.group_aggregation(meta,env)
    n=one.T@np.isfinite(y)
    count=one.T@np.nan_to_num(y)
    freq=np.divide(count,2*n,out=np.full_like(count,np.nan),where=n>=3)
    profile=env[[exposure,"lon","lat","block"]].assign(n_called=n,alt_frequency=freq)
    folder.mkdir(exist_ok=True)
    profile.to_csv(folder/"candidate_groups.tsv",sep="\t")
    local=audit[audit.chrom.eq(row.chrom)&audit.position.sub(row.position).abs().le(1_000_000)]
    neighbors=local.position.sub(row.position).abs().nsmallest(40).index
    ld=[]
    for i in neighbors:
        other=dose[i]
        ok=np.isfinite(y)&np.isfinite(other)
        r2=np.corrcoef(y[ok],other[ok])[0,1]**2 if ok.sum()>=50 and min(y[ok].std(),other[ok].std())>0 else np.nan
        ld.append({"locus":audit.locus.iloc[i],"pos":audit.position.iloc[i],"n":int(ok.sum()),"r2":r2})
    ld=pd.DataFrame(ld)
    engine.atomic_tsv(ld,folder/"candidate_ld.tsv")
    fig,ax=plt.subplots(2,2,figsize=(11,8),layout="constrained")
    ax[0,0].scatter(profile[exposure],freq,s=5+2*n,alpha=.62,color="#1a6e80")
    ax[0,0].set(xlabel=exposure,ylabel="Called ALT frequency",title="Observed climate gradient")
    sc=ax[0,1].scatter(profile.lon,profile.lat,c=freq,s=5+2*n,cmap="viridis",vmin=0,vmax=1)
    fig.colorbar(sc,ax=ax[0,1],label="ALT frequency")
    ax[0,1].set(xlabel="Longitude",ylabel="Latitude",title="Group frequencies")
    ax[1,0].scatter(ld.pos/1e6,ld.r2,s=15,color="#1a6e80")
    ax[1,0].axvline(row.position/1e6,color=".6",ls="--")
    ax[1,0].set(xlabel=f"Chr {row.chrom} (Mb)",ylabel="Pairwise r²",title="Local dosage LD")
    selected=model.nsmallest(7,"p").sort_values("beta")
    ax[1,1].errorbar(selected.beta,np.arange(len(selected)),xerr=np.vstack(
        (selected.beta-selected.ci95_lo,selected.ci95_hi-selected.beta)),fmt="o",ms=3)
    ax[1,1].set(yticks=np.arange(len(selected)),yticklabels=selected.environment,
                xlabel="Dosage change per exposure SD",title="Exploratory effects")
    ax[1,1].axvline(0,color=".6",ls=":")
    fig.suptitle(f"{locus} • {row.sv_type} • unresolved missing {np.isnan(y).mean():.1%}")
    save(fig,folder,"Fig4_candidate")
    region=data[data.chrom.eq(row.chrom)&data.position.sub(row.position).abs().le(1_000_000)&
                data.environment.eq(exposure)]
    engine.atomic_tsv(region,folder/"regional_associations.tsv")
    f,axis=plt.subplots(figsize=(8,4),layout="constrained")
    axis.scatter(region.position/1e6,-np.log10(region.p.clip(lower=1e-300)),s=17)
    axis.axvline(row.position/1e6,ls=":",color=".45")
    axis.set(xlabel=f"Chr {row.chrom} (Mb)",ylabel="−log₁₀ diagnostic P",
             title=f"{locus} • {exposure} • association records in this run")
    save(f,folder,"Fig4_region")
    engine.atomic_tsv(rows,folder/"annotation_contract.tsv")


def fig5(args,folder):
    stage=args.out/"prediction"
    if not (stage/"complete.json").is_file():
        (folder/"prediction_pending.txt").write_text("Spatial prediction is an independent optional stage.\n")
        return
    metrics=read_tsv(stage/"metrics.tsv")
    matrix=metrics.pivot(index="environment",columns="model",values="skill_vs_mean")
    fig,ax=plt.subplots(figsize=(10,5),layout="constrained")
    v=max(.2,float(np.abs(matrix.to_numpy()).max()))
    h=expanded.heat(ax,matrix,"Nested spatial predictions • OOF skill",(-v,v))
    fig.colorbar(h,ax=ax)
    save(fig,folder,"Fig5_prediction")
    results=read_tsv(stage/"predictions.tsv.gz")
    selected=results[(results.model.eq("geography_sv"))&(results.environment.eq(results.environment.iloc[0]))]
    fig,ax=plt.subplots(1,2,figsize=(10,4.5),layout="constrained")
    ax[0].scatter(selected.truth,selected.prediction,s=14,alpha=.65)
    ax[0].axline((0,0),slope=1,ls=":",color=".5")
    ax[0].set(xlabel="Observed",ylabel="OOF prediction",title=selected.environment.iloc[0])
    ax[1].scatter(selected.prediction,selected.residual,s=14,alpha=.65)
    ax[1].axhline(0,ls=":",color=".5")
    ax[1].set(xlabel="OOF prediction",ylabel="Observed minus predicted",title="Spatial holdout residuals")
    save(fig,folder,"Fig5_oof_and_residuals")
    for name in ("metrics.tsv","paired.tsv","predictions.tsv.gz","feature_stability.tsv"):
        shutil.copyfile(stage/name,folder/name)


def render_release(args,cfg,out,defs,env):
    root=args.out/args.evidence_stage
    manifest=json.loads((root/"manifest.json").read_text())
    if engine.sha(root/"associations.tsv.gz")!=manifest["outputs_sha256"]["associations.tsv.gz"]:
        raise ValueError("Figure inputs differ from evidence receipt")
    if manifest["production"]!=(args.mode=="production") or manifest["work_spec"]!=cfg["work_spec"]:
        raise ValueError("Figure stage and evidence scope disagree")
    inventory=read_tsv(root/"alt_inventory.tsv.gz",dtype={"chrom":str})
    primary=read_tsv(root/"associations.tsv.gz")
    data=primary.merge(inventory[["locus","chrom","position"]],on="locus",validate="m:1")
    figs=[out/f"fig{i}" for i in range(1,6)]
    for folder in figs:
        folder.mkdir(exist_ok=True)
    fig1(figs[0])
    fig2(args,cfg,env,figs[1])
    fig3(data,manifest,figs[2],cfg,args)
    fig4(args,data,inventory,env,figs[3])
    fig5(args,figs[4])
    for i,folder in enumerate(figs,1):
        (folder/"CAPTION.md").write_text(f"# Fig. {i}\n\nScope {manifest['scope']}. See the release guide for exact data and scope.\n")
    engine.atomic_json({"scope":manifest["scope"],"evidence_sha256":engine.sha(root/"manifest.json"),
        "files":{str(p.relative_to(out)):engine.sha(p) for p in out.glob("fig*/**/*") if p.is_file()}},
        out/"complete.json")
