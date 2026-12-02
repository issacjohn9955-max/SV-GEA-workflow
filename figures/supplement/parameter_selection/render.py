"""Render observed SV imputation and parameter diagnostics in paper and presentation sizes."""
import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
COLOR = ("#256987","#C65B37","#778C47","#776695","#334D5C")
plt.style.use(REPO / "figures/shared/sv_gea.mplstyle")


def read(root, name):
    return pd.read_csv(root/name,sep="\t")


def imputation(root, ax):
    scenarios = read(root,"imputation_scenarios.tsv")
    reps = scenarios[scenarios.batch.eq("scenarios") & ~scenarios.structured]
    for index, (column,label) in enumerate([("concordance_called","GT concordance"),("nrc_called","NRC"),
                                             ("exact_alt_f1_all","Exact ALT F1")]):
        m = reps[reps.method.eq("model")].groupby("rate")[column].agg(["mean","std"])
        ax[0,0].errorbar(m.index*100,m["mean"],yerr=m["std"],capthick=1,capsize=2,
                         marker="o",ms=4,color=COLOR[index],label=label)
    ax[0,0].set(xlabel="Randomly masked GT (%)",ylabel="Observed accuracy",ylim=(0,1.02),title="A  Masking stress test")
    ax[0,0].legend(fontsize="small")
    independent = scenarios[scenarios.batch.eq("genome_validation")]
    thresh = independent[independent.method.str.startswith("threshold_")]
    for idx,(col,label) in enumerate([("concordance_called","GT concordance"),("nrc_called","NRC")]):
        m = thresh.groupby("method")[["coverage",col]].mean()
        ax[0,1].plot(m.coverage,m[col],marker="o",ms=4,color=COLOR[idx],label=label)
    selected = read(root,"panel_quality/accuracy_by_population.tsv")
    overall = selected[selected.dimension.eq("overall") & selected.method.eq("accepted_gt")].iloc[0]
    ax[0,1].scatter(overall.coverage,overall.concordance_called,marker="D",color=COLOR[0],s=42,
                    edgecolors="black",linewidths=.5,label="Selected rule")
    ax[0,1].set(xlabel="Fraction of held-out cells called",ylabel="Accuracy among calls",
                xlim=(0,1),ylim=(.4,1.02),title="B  Accuracy and coverage")
    ax[0,1].legend(fontsize="small")
    vals=np.array([[overall[f"truth_{i}_pred_{j}"] for j in range(4)] for i in range(3)],dtype=float)
    proportions=vals/vals.sum(axis=1,keepdims=True)
    ax[1,0].imshow(proportions,cmap="Blues",vmin=0,vmax=1)
    for i,j in np.ndindex(proportions.shape):
        ax[1,0].text(j,i,f"{proportions[i,j]*100:.1f}%",ha="center",va="center",
                     color="white" if proportions[i,j]>.55 else COLOR[-1],fontsize="small")
    ax[1,0].set(xticks=range(4),xticklabels=["0/0","0/1","1/1","Unresolved"],
                yticks=range(3),yticklabels=["0/0","0/1","1/1"],xlabel="Accepted prediction",
                ylabel="Held-out genotype",title="C  Row-normalized confusion matrix")
    pop = selected[selected.dimension.eq("population_category") & selected.method.eq("accepted_gt")]
    labels = {"Chinese indigenous":"Chinese indigenous","Junglefowl taxa":"Junglefowl",
              "Other domestic breeds":"Other domestic","Selected breeds":"Selected breeds"}
    xy = np.arange(len(pop))
    ax[1,1].barh(xy,pop.coverage,color=COLOR[0],height=.48)
    ax[1,1].set(yticks=xy,yticklabels=[labels.get(s,s) for s in pop.stratum],xlim=(0,.28),
                xlabel="Fraction of held-out cells accepted",title="D  Validation by population")
    for j, row in enumerate(pop.itertuples()):
        ax[1,1].text(row.coverage+.005,j,f"{row.concordance_called*100:.1f}% exact",va="center",fontsize="small")


def structure(root, ax):
    scores = read(root,"structure/pca_scores_main.tsv")
    labels=read(REPO,"figures/fig1/output/gea/data/individual_classification.tsv")[["sample","population_category"]]
    scores=scores.merge(labels,on="sample",validate="one_to_one")
    eigen = read(root,"structure/pca_eigenvalues_main.tsv")
    for panel,(a,b,title) in zip((ax[0,0],ax[0,1],ax[1,0]),[(1,2,"A  PC1–PC2"),
                              (6,7,"B  PC6–PC7"),(9,10,"C  PC9–PC10")]):
        for i,(key,group) in enumerate(scores.groupby("population_category")):
            panel.scatter(group[f"PC{a}"],group[f"PC{b}"],s=6,alpha=.62,label=key,color=COLOR[i%len(COLOR)],
                          edgecolors="none",rasterized=True)
        panel.set(xlabel=f"PC{a} ({eigen.fraction.iloc[a-1]*100:.2f}%)",
                  ylabel=f"PC{b} ({eigen.fraction.iloc[b-1]*100:.2f}%)",title=title)
    ax[0,0].legend(fontsize=6,loc="best")
    q=eigen.iloc[:40]
    ax[1,1].plot(q.component,q.fraction*100,color=COLOR[0],label="Component")
    right=ax[1,1].twinx()
    right.plot(q.component,q.cumulative*100,color=COLOR[1],lw=1.5,label="Cumulative")
    for x in (5,10):
        ax[1,1].axvline(x,color="#8F9DA8",linestyle=":",linewidth=.9)
    ax[1,1].set(xlabel="Component",ylabel="Component PVE (%)",title="D  Variance explained")
    right.set(ylabel="Cumulative PVE (%)")
    handles,legend=ax[1,1].get_legend_handles_labels()
    r_handles,r_legend=right.get_legend_handles_labels()
    ax[1,1].legend(handles+r_handles,legend+r_legend,fontsize="small",loc="center right")


def pc_comparison(root, ax):
    rank = read(root,"pc_group_verified/group_observed.tsv")
    rank = rank[rank.method.eq("partial_rank")]
    rda = read(root,"pc_group_verified/partial_rda.tsv")
    raw=read(root,"pc_lfmm/observed.tsv")
    null=read(root,"pc_lfmm/spatial_simulations.tsv")
    for i,n in enumerate((5,10)):
        data=rank[rank.pc.eq(n)]
        ax[0,0].plot(data.environment,data.raw_lambda,marker="o",label=f"PC{n}",color=COLOR[i])
        data=raw[raw.pc.eq(n)]
        ax[0,1].plot(data.environment,data.raw_lambda,marker="o",label=f"PC{n}",color=COLOR[i])
    for pane,txt in ((ax[0,0],"A  Group-level partial rank"),(ax[0,1],"B  Individual-level LFMM2, K=5")):
        pane.axhline(1,lw=1,ls="--",color="#738491")
        pane.set(title=txt,ylabel="Raw genomic inflation")
        pane.legend(fontsize="small")
    xpos=np.arange(len(rda))
    ax[1,0].bar(xpos-.14,rda.heldout_reduced_mse,.28,color=COLOR[0],label="Covariates")
    ax[1,0].bar(xpos+.14,rda.heldout_rda_mse,.28,color=COLOR[1],label="Covariates + climate")
    ax[1,0].set(title="C  RDA prediction in held-out blocks",ylabel="Standardized MSE",xticks=xpos,xticklabels=["PC5","PC10"])
    ax[1,0].legend(fontsize="small")
    for i,n in enumerate((5,10)):
        d=null[null.pc.eq(n)].groupby("spatial_range_km").fpr_05.mean()
        ax[1,1].plot(d.index,d.values*100,marker="o",label=f"PC{n}",color=COLOR[i])
    ax[1,1].axhline(5,ls="--",color="#738491")
    ax[1,1].set(title="D  Spatial-null LFMM2 false positives",xlabel="Correlation range (km)",ylabel="P < 0.05 (%)",ylim=(0,25))
    ax[1,1].legend(fontsize="small")


def latent(root, ax):
    sims=read(root,"k_joint/spatial_simulations.tsv")
    observed=read(root,"k_joint/observed.tsv")
    for i,p in enumerate((5,10)):
        s=sims[sims.pc.eq(p)].groupby("k").mean(numeric_only=True)
        ax[0,0].plot(s.index,s.fpr_05*100,marker="o",color=COLOR[i],label=f"PC{p}")
        ax[0,1].plot(s.index,s.gc_any_bh*100,marker="o",color=COLOR[i],label=f"PC{p}")
        ax[1,0].plot(s.index,s.injection_matched_power*100,marker="o",color=COLOR[i],label=f"PC{p}")
        t=observed[observed.pc.eq(p)].groupby("k").residual_pc11_20_rms.mean()
        ax[1,1].plot(t.index,t,marker="o",color=COLOR[i],label=f"PC{p}")
    ax[0,0].axhline(5,color="#738491",ls="--")
    ax[0,1].axhline(5,color="#738491",ls="--")
    settings=[("A  Raw false-positive rate","P < 0.05 (%)"),("B  False discoveries under the global null","Trials with BH discoveries (%)"),
              ("C  Effect recovery at matched empirical size","Injected effects recovered (%)"),
              ("D  Residual genetic structure","RMS corr. with PC11–PC20")]
    for axis,(title,label) in zip(ax.flat,settings):
        axis.set(title=title,xlabel="LFMM2 latent factors (K)",ylabel=label)
        axis.legend(fontsize="small")


def qq_panel(root, ax):
    env=["bio3","bio15","bio18","wind","srad"]
    for i,name in enumerate(env):
        axis=ax.flat[i]
        for j,(p,k) in enumerate(((5,5),(5,20),(10,20))):
            d=np.load(root/f"k_joint/effect_pc{p}_k{k}_{name}.npz")
            m=len(d["p_raw"])
            ids=np.unique(np.r_[np.geomspace(1,m,390).astype(int)-1,0])
            theoretical=-np.log10((ids+.5)/m)
            for stat,style in (("p_raw","-"),("p_gc","--")):
                vals=-np.log10(np.clip(np.sort(d[stat])[ids],1e-50,1))
                axis.plot(theoretical,vals,style,color=COLOR[j],lw=1,label=f"PC{p}, K={k}" if stat=="p_raw" else None)
        axis.plot([0,5],[0,5],color="#8A939C",ls=":",lw=.9)
        axis.set(xlim=(0,5),title=name,xlabel="Expected −log₁₀(P)",ylabel="Observed −log₁₀(P)")
    last=ax.flat[5]
    handles, labels=ax.flat[0].get_legend_handles_labels()
    last.legend(handles,labels,loc="center",fontsize="medium")
    last.text(.5,.26,"Solid  raw P\nDashed  genomic control",ha="center",transform=last.transAxes)
    last.set_axis_off()


def panel_qc(root, ax):
    chrom = read(root,"panel_quality/chromosome_imputation.tsv")
    chrom = chrom[chrom.chrom.astype(str).str.isdecimal()].copy()
    chrom["order"] = chrom.chrom.astype(int)
    chrom=chrom.sort_values("order")
    sample = read(root,"panel_quality/sample_quality.tsv.gz")
    v = read(root,"panel_quality/variant_quality.tsv.gz")
    data = v[v.n_imputed>0]
    ax[0,0].hist(sample.missing_before*100,bins=np.linspace(0,np.ceil(sample.missing_before.max()*100),35),color=COLOR[0],alpha=.75)
    ax[0,0].set(title="A  Original sample missingness",xlabel="Missing or partial GT (%)",ylabel="Samples (log scale)",yscale="log")
    ax[0,1].bar(chrom.order,chrom.n_imputed,color=COLOR[0])
    ax[0,1].set(title="B  Accepted fills by autosome",xlabel="Chromosome",ylabel="Accepted GT")
    delta=(data.new_alt_freq-data.alt_freq)*100
    ax[1,0].hist(delta,bins=53,color=COLOR[0])
    ax[1,0].axvline(0,color="#738491",linestyle="--",linewidth=1)
    ax[1,0].set(title="C  ALT-frequency change at edited loci",xlabel="After − before (percentage points)",ylabel="SV records")
    ax[1,1].hist(data.original_missing*100,bins=np.linspace(0,20,31),alpha=.6,color=COLOR[0],label="Original")
    ax[1,1].hist(data.derived_missing*100,bins=np.linspace(0,20,31),histtype="step",lw=1.5,color=COLOR[1],label="Derived")
    ax[1,1].set(title="D  Missingness at 5,214 edited loci",xlabel="Missing or partial GT (%)",ylabel="SV records")
    ax[1,1].legend(fontsize="small")


def structure_pairs(root, ax):
    s = read(root,"structure/pca_scores_main.tsv")
    eigen = read(root,"structure/pca_eigenvalues_main.tsv")
    labels=read(REPO,"figures/fig1/output/gea/data/individual_classification.tsv")[["sample","population_category"]]
    s=s.merge(labels,on="sample",validate="one_to_one")
    for pane,(a,b) in zip(ax.flat,((1,3),(2,3),(4,5),(8,9))):
        for i,(key,g) in enumerate(s.groupby("population_category")):
            pane.scatter(g[f"PC{a}"],g[f"PC{b}"],s=6,alpha=.65,label=key,color=COLOR[i],
                         edgecolors="none",rasterized=True)
        pane.set(xlabel=f"PC{a} ({eigen.fraction.iloc[a-1]*100:.2f}%)",
                 ylabel=f"PC{b} ({eigen.fraction.iloc[b-1]*100:.2f}%)")
    ax[0,0].legend(fontsize=7)


def decision_flow(root, ax):
    import json
    with (root/"final_panel_imputed_v1/manifest.json").open() as handle:
        panel=json.load(handle)
    pane=ax[0,0]
    pane.set(xlim=(0,1),ylim=(0,1))
    pane.axis("off")
    labels=[
        ("SV-only prediction","79,200 original records"),
        ("Independent masking","39 autosomes"),
        ("Selective GT freeze",f'{panel["imputed"]:,} accepted fills'),
        ("Explicit PC selection","PC5 working specification"),
        ("LFMM2 K selection","Spatial tail calibration failed"),
        ("Production configuration","Pending scientific acceptance"),
    ]
    positions=((.19,.71),(.5,.71),(.81,.71),(.81,.29),(.50,.29),(.19,.29))
    for i,((name,detail),(x,y)) in enumerate(zip(labels,positions)):
        shade="#E8F3F7" if i<4 else "#FFF1E7"
        ink=COLOR[0] if i<4 else COLOR[1]
        box=plt.Rectangle((x-.135,y-.13),.27,.26,facecolor=shade,edgecolor=ink,lw=1.3)
        pane.add_patch(box)
        pane.text(x,y+.036,name,ha="center",va="center",color=ink,weight="bold",fontsize="large")
        pane.text(x,y-.045,detail,ha="center",va="center",color=COLOR[-1],fontsize="small")
    for first,second in zip(positions,positions[1:]):
        x,y=first
        a,b=second
        if x==a:
            start_,stop_=(x,y-.13),(a,b+.13)
        else:
            offset=.136*np.sign(a-x)
            start_,stop_=(x+offset,y),(a-offset,b)
        pane.annotate("",xy=stop_,xytext=start_,
                      arrowprops={"arrowstyle":"->","linewidth":1.0,"color":"#738491"})


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run",required=True,type=Path)
    parser.add_argument("--output",required=True,type=Path)
    args=parser.parse_args()
    writers=[("imputation","imputation_validation",imputation,2,2),
             ("imputation","panel_qc",panel_qc,2,2),
             ("pc_selection","genomewide_pca",structure,2,2),
             ("pc_selection","pca_pairs",structure_pairs,2,2),
             ("pc_selection","pc_comparison",pc_comparison,2,2),
             ("lfmm_k_selection","lfmm_qq",qq_panel,2,3),
             ("joint_sensitivity","pc_k_sensitivity",latent,2,2),
             ("joint_sensitivity","decision_flow",decision_flow,1,1)]
    rows=[]
    for category,name,func,r,c in writers:
        paths={}
        for mode,size,scale in (("paper",(9.1,6.4),1),("ppt",(12.8,7.2),1.18)):
            folder=args.output/category/mode
            folder.mkdir(parents=True,exist_ok=True)
            with plt.rc_context({"font.size":9*scale,"axes.labelsize":9*scale,"axes.titlesize":10*scale,
                                 "svg.fonttype":"none"}):
                fig,axes=plt.subplots(r,c,figsize=size,squeeze=False)
                func(args.run,axes)
                for fmt in ("png","pdf","svg"):
                    path=folder/f"{name}.{fmt}"
                    fig.savefig(path,dpi=300)
                    paths[f"{mode}_{fmt}"]=str(path.resolve().relative_to(REPO))
                plt.close(fig)
        rows.append(dict(figure=name,scope="parameter_diagnostics",**paths))
    with (args.output/"manifest.tsv").open("w") as handle:
        writer=csv.DictWriter(handle,fieldnames=list(rows[0]),delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


if __name__=="__main__":
    main()
