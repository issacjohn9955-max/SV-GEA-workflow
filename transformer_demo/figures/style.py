"""Shared print style. Per-figure programs only read their own data folders."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

COLORS = ["#486f97","#bb751e","#3e846b","#943e73","#626975","#447c86"]
MODEL_COLOR = dict(zip(["B0","B1","B2","T1","T_no_bp","T_context_shuffled"], COLORS))
MODEL_LABEL = {"B0":"B0 prior", "B1":"B1 donors", "B2":"B2 CNN","T1":"T1 Transformer",
               "T_no_bp":"T1 without bp", "T_context_shuffled":"T1 shuffled GT"}
matplotlib.rcParams.update({"font.family":"DejaVu Sans","font.size":8,"axes.titlesize":9,
                            "axes.labelsize":8,"legend.fontsize":7,"axes.spines.top":False,
                            "axes.spines.right":False,"axes.linewidth":.7,
                            "figure.facecolor":"white","savefig.facecolor":"white",
                            "pdf.fonttype":42,"svg.fonttype":"none","axes.titlepad":8})


def read(home,name):
    return pd.read_csv(home/"data"/name,sep="\t")


def finish(fig, axes, home, title):
    for i, ax in enumerate(axes):
        ax.text(-.15,1.10,chr(65+i),transform=ax.transAxes,size=11,weight="bold",ha="left",va="bottom")
    fig.suptitle(title,fontsize=12,weight="bold")
    for suffix in ("png","pdf","svg"):
        fig.savefig(home/f"{home.name}.{suffix}",dpi=600,bbox_inches="tight",pad_inches=.09)
    plt.close(fig)
