"""Render observed QC, independent simulations and the masked SNP pilot."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
import numpy as np
import pandas as pd

COLORS=["#184868","#29877a","#cf784e","#9f4145"]
ROOT=Path(__file__).resolve().parents[1]


def format_axis(ax):
    ax.spines[["top","right"]].set_visible(False)
    ax.grid(axis="y",alpha=.17)
    ax.set_axisbelow(True)


def render(data, output, mode):
    plt.rcParams.update({"font.family":"DejaVu Sans","font.size":10 if mode=="paper" else 13,
                         "axes.titleweight":"bold","svg.fonttype":"none","pdf.fonttype":42})
    fig, axes=plt.subplots(2,2,figsize=(12,8) if mode=="paper" else (15,9))
    for ax in axes.flat:
        format_axis(ax)
    raw=pd.read_csv(data/"raw_call_evidence.tsv",sep="\t")
    call=raw.pivot(index="chrom",columns="status",values="cells")
    select=["1","5","10","22","Z","W"]
    value=call.loc[select,"missing_both"]/call.loc[select].sum(axis=1)
    ax=axes[0,0]
    ax.bar(select,value,color=[COLORS[0]]*4+[COLORS[2]]*2)
    ax.yaxis.set_major_formatter(PercentFormatter(1))
    ax.set(title="A   Observed raw GT missingness",xlabel="Chromosome",ylabel="Missing sample × record cells")
    sim=pd.read_csv(data/"holdout_summary.tsv",sep="\t")
    sim=sim[(sim.climate=="observed")&(sim.case=="mixed")].set_index(["method","mechanism"])
    ax=axes[0,1]
    for j,(method,label) in enumerate([("GLS_complete_case","Observed only"),
                                       ("GLS_IPW_crossfit","Estimated IPW"),("GLS_IPW_oracle","Oracle IPW")]):
        model=sim.loc[method].loc[["MCAR","MAR","MNAR"]]
        ax.bar(np.arange(3)+(j-1)*.23, model.mean_environment_fdp,.21,color=COLORS[j],label=label,
               yerr=1.96*model.mean_environment_fdp_mcse,capsize=2)
    ax.axhline(.05,color="#8a4050",ls="--",lw=1)
    ax.set(xticks=np.arange(3),xticklabels=["MCAR","MAR","MNAR"],
           ylabel="Mean per-environment FDR",title="B   Fixed climate · independent simulation")
    ax.yaxis.set_major_formatter(PercentFormatter(1))
    ax.legend(frameon=False,fontsize="small")
    ax=axes[1,0]
    effects=[.2,.4,.8,1.2]
    for j,(model,label) in enumerate([("PC5_K0","PC5, no latent factors"),("PC5_K20","PC5, K20"),
                                      ("PC10_K20","PC10, K20"),("matern32","Matérn, PC5/K20")]):
        row=sim.loc[(model,"complete")]
        ax.plot(effects,[row[f"power_{x}"] for x in effects],marker=["o","s","^","d"][j],
                label=label,color=COLORS[j])
    ax.set(title="C   Fixed climate · complete simulated responses",xlabel="Effect magnitude (residual SD units)",
           ylabel="BH power")
    ax.set_ylim(0,1)
    ax.yaxis.set_major_formatter(PercentFormatter(1))
    ax.legend(frameon=False,fontsize="small")
    ax=axes[1,1]
    snp=pd.read_csv(data/"snp_pilot.tsv",sep="\t")
    for j,(key,label) in enumerate([("SNP","SNP"),("SV","SV"),("SNP_plus_SV","SNP + SV")]):
        x=snp[snp.method.eq(key)].sort_values("coverage")
        ax.plot(x.coverage,x.concordance,marker="o",label=label,color=COLORS[j])
    ax.set(title="D   Chr1 held-out masked genotypes",xlabel="Accepted fraction of masked calls",ylabel="Exact concordance")
    ax.yaxis.set_major_formatter(PercentFormatter(1))
    ax.xaxis.set_major_formatter(PercentFormatter(1))
    ax.legend(frameon=False,fontsize="small")
    fig.tight_layout(pad=2.0)
    for suffix in ("png","pdf","svg"):
        fig.savefig(output/f"validation_{mode}.{suffix}",dpi=350,facecolor="white")
    plt.close(fig)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data",type=Path,default=ROOT/"docs/workflow_development_v2/data")
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args()
    a.output.mkdir(parents=True,exist_ok=True)
    for mode in ("paper","ppt"):
        render(a.data,a.output,mode)


if __name__=="__main__":
    main()
