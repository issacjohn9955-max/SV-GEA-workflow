"""Render the calibration, power and coverage comparison from benchmark TSVs."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parents[1]
LABELS={"LFMM2_GC":"LFMM2 + GC","LFMM2_CR2":"LFMM2 + CR2",
        "LFMM2_spatial_500":"LFMM2 spatial 500 km","LFMM2_spatial_1500":"LFMM2 spatial 1,500 km",
        "group_spatial_GLS":"Group spatial GLS","group_spatial_null_750":"Climate null 750 km"}
PALETTE=["#29475D","#487C9A","#7D6C9A","#B25C42","#4C8761","#9C843A"]


def panel(ax, raw, case, metric, baseline, xlabel, title, limit=None):
    rows=raw[raw.case.eq(case)].set_index("method").reindex(LABELS)
    for j,(method,label) in enumerate(LABELS.items()):
        row=rows.loc[method]
        value=row[metric]
        if not np.isfinite(value):
            continue
        lo,hi=row[f"{metric}_lo"],row[f"{metric}_hi"]
        ax.errorbar(value*100,j,xerr=np.array([[max(0,value-lo)*100],[max(0,hi-value)*100]]),
                    marker="o",color=PALETTE[j],capsize=3)
    if baseline is not None:
        ax.axvline(baseline,color="#667886",ls="--")
    ax.set(yticks=np.arange(len(LABELS)),yticklabels=list(LABELS.values()),
           ylim=(len(LABELS)-.5,-.5),xlabel=xlabel,title=title)
    if limit:
        ax.set_xlim(limit)


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("summary",type=Path)
    ap.add_argument("out",type=Path)
    args=ap.parse_args()
    data=pd.read_csv(args.summary,sep="\t")
    plt.style.use(ROOT/"figures/shared/sv_gea.mplstyle")
    args.out.mkdir(parents=True,exist_ok=True)
    for name,dimensions,scale in (("paper",(10,6.6),1),("ppt",(13.33,7.5),1.12)):
        with plt.rc_context({"font.size":9*scale,"axes.labelsize":9*scale,"axes.titlesize":10*scale,
                             "svg.fonttype":"none"}):
            expanded=data[data.phase.eq("expanded_final")]
            f, ax=plt.subplots(2,2,figsize=dimensions)
            panel(ax[0,0],expanded,"global_null","fdp",5,"Families with a BH rejection (%)",
                  "A  Global null · 50,472 ALT")
            panel(ax[0,1],expanded,"mixed","fdp",5,"False discovery rate (%)",
                  "B  Mixed null · 50,472 ALT")
            panel(ax[1,0],expanded,"mixed","bh_power",None,"Signals recovered (%)",
                  "C  BH power · 50,472 ALT")
            focus=expanded[~expanded.method.eq("group_spatial_null_750")]
            panel(ax[1,1],focus,"mixed","signal_coverage",95,"95% interval coverage (%)",
                  "D  Coverage for injected effects",(75,100))
            for suffix in ("pdf","png","svg"):
                f.savefig(args.out/f"method_comparison_{name}.{suffix}",dpi=300)
            plt.close(f)
            gls=data[data.method.eq("group_spatial_GLS")]
            stages=["screen_v2","holdout","expanded_final","balanced","fixed_climate"]
            names=["Screen","Independent subset","Full family","Group-size sensitivity","Fixed climate"]
            f,ax=plt.subplots(1,2,figsize=dimensions)
            for j,(metric, title) in enumerate((("fdp","A  Family errors"),
                                               ("fpr_4","B  Extreme null tail"))):
                for k,case in enumerate(("global_null","mixed")):
                    s=gls[gls.case.eq(case)].set_index("phase").reindex(stages)
                    factor=100 if j==0 else 1/(.05/50472)
                    y=np.arange(len(stages))+(k-.5)*.15
                    v=s[metric].to_numpy()
                    lo=s[f"{metric}_lo"].to_numpy()
                    hi=s[f"{metric}_hi"].to_numpy()
                    ax[j].errorbar(v*factor,y,xerr=np.array([np.maximum(0,v-lo),np.maximum(0,hi-v)])*factor,
                                   label=case.replace("_"," ").capitalize(),fmt="o",capsize=3,color=PALETTE[k+1])
                ax[j].axvline(5 if j==0 else 1,color="#667886",ls="--")
                ax[j].set(yticks=np.arange(len(stages)),yticklabels=names,ylim=(len(stages)-.5,-.5),title=title)
                ax[j].set_xlabel("Error rate (%)" if j==0 else "Observed / nominal tail probability")
                ax[j].legend(fontsize="small")
            for suffix in ("pdf","png","svg"):
                f.savefig(args.out/f"gls_validation_{name}.{suffix}",dpi=300)
            plt.close(f)


if __name__=="__main__":
    main()
