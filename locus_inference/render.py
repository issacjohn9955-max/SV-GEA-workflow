"""Draw audited denominators and independent calibration results for incomplete SVs."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parents[1]
METHODS=("LFMM2_CR2","LFMM2_spatial_500","group_spatial_GLS")
LABELS=("LFMM2 CR2","LFMM2 spatial","Group spatial GLS")
COLORS=("#296B86","#AD6745","#477D62")


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("data",type=Path)
    p.add_argument("out",type=Path)
    a=p.parse_args()
    a.out.mkdir(parents=True,exist_ok=True)
    plt.style.use(ROOT/"figures/shared/sv_gea.mplstyle")
    counts=pd.read_csv(a.data/"eligibility_comparison.tsv",sep="\t").set_index("method").loc[list(METHODS)]
    v=pd.read_csv(a.data/"missing_validation.tsv",sep="\t")
    bound=pd.read_csv(a.data/"bounds_by_missing.tsv",sep="\t")
    held=v[v.phase.eq("missing_holdout")]
    for mode,dim,scale in (("paper",(10.2,6.6),1),("ppt",(13.33,7.5),1.08)):
        with plt.rc_context({"font.size":9*scale,"axes.labelsize":9*scale,"axes.titlesize":10*scale,
                             "svg.fonttype":"none"}):
            fig,ax=plt.subplots(2,2,figsize=dim)
            x=np.arange(4)
            kept=np.r_[counts.old_tests.iloc[0],counts.retained_from_previous]
            added=np.r_[0,counts.added_incomplete]
            ax[0,0].bar(x,kept/1000,color=COLORS[0],label="Previous ALT retained")
            ax[0,0].bar(x,added/1000,bottom=kept/1000,color=COLORS[2],label="Previously excluded")
            ax[0,0].set(xticks=x,xticklabels=("Former filter",*LABELS),title="A  Testable ALT denominators",
                        ylabel="ALT features (thousands)")
            ax[0,0].tick_params(axis="x",rotation=14)
            ax[0,0].legend(fontsize="small")
            mechanisms=["complete","observed","MCAR","MAR","MNAR"]
            xx=np.arange(len(mechanisms))
            for i,(method,label,color) in enumerate(zip(METHODS,LABELS,COLORS)):
                m=held[held.method.eq(method)&held.case.eq("mixed")].set_index("mechanism").loc[mechanisms]
                df=m.fdp.to_numpy()
                error=np.array([df-m.fdp_lo,m.fdp_hi-df])*100
                ax[0,1].errorbar(xx+(i-1)*.13,df*100,yerr=error,fmt="o",capsize=3,label=label,color=color)
                ax[1,0].plot(xx,m.power*100,"o-",color=color,label=label)
            ax[0,1].axhline(5,color="#637880",ls="--")
            labs=["Complete","Actual masks","MCAR","MAR","MNAR"]
            ax[0,1].set(xticks=xx,xticklabels=labs,title="B  Independent mixed-null FDR",ylabel="FDR (%)")
            ax[0,1].legend(fontsize="small")
            ax[1,0].set(xticks=xx,xticklabels=labs,title="C  Effect recovery in the same families",ylabel="BH power (%)",
                        ylim=(0,74))
            ax[1,0].legend(fontsize="small")
            ax[1,1].bar(xx,bound.sign_identified_fraction*100,color=COLORS[2])
            ax[1,1].set(xticks=xx,xticklabels=["0%","≤2.5%","2.5–10%","10–25%",">25%"],
                         ylabel="Identified coefficient sign (%)",xlabel="Unresolved GT",
                         title="D  Worst-case bounds for missing GT",ylim=(0,106))
            for suffix in ("png","pdf","svg"):
                fig.savefig(a.out/f"locus_inference_{mode}.{suffix}",dpi=300)
            plt.close(fig)


if __name__=="__main__":
    main()
