import json
from pathlib import Path
import sys

HOME=Path(__file__).resolve().parent
sys.path.insert(0,str(HOME.parent))
from style import COLORS, finish, plt, read

audit=json.loads((HOME/"data/data_audit.json").read_text())
arch=json.loads((HOME/"data/architecture.json").read_text())
fig, axs=plt.subplots(2,2,figsize=(7.55,5.35),layout="constrained",gridspec_kw={"height_ratios":[1.45,1]})
a,b,c,d=axs.flat
for ax in (a,b):
    ax.set_axis_off()
a.set_title("Observed GT and artificial masking",loc="left")
a.text(.04,.83,"0 = 0/0    1 = 0/1    2 = 1/1    NA = original missing",transform=a.transAxes)
a.text(.04,.65,"Input window    0     1      2     NA     1     PAD",transform=a.transAxes,
       bbox={"facecolor":"#ebf3f7","edgecolor":"none","pad":6})
a.text(.04,.47,"Masked input  0  MASK  2     NA     1     PAD",transform=a.transAxes,
       bbox={"facecolor":"#f2e7ef","edgecolor":"none","pad":6})
a.text(.04,.29,"Loss target            1        (only artificially hidden GT)",transform=a.transAxes)
a.text(.04,.10,f"{audit['samples']:,} birds × {audit['demo_sites']:,} SVs → {audit['windows']} windows per bird\n"
       "Chromosome boundaries retained; tail windows padded",transform=a.transAxes)
b.set_title("Actual encoder and tensor shapes",loc="left")
labels=["Add GT + chr + SV type + 17 numeric features",
        "Hidden [96, 64, 48] → Q / K / V [96, 4, 64, 12]",
        "2× pre-LN Attention [96, 4, 64, 64] + bp bias",
        "Residual + FFN [96, 64, 128] + residual",
        "Logits [96, 64, 3] + log prior | pool [96, 48]"]
for j,L in enumerate(labels):
    y=.88-.17*j
    b.text(.5,y,L,transform=b.transAxes,ha="center",va="center",
           bbox={"boxstyle":"round,pad=.32","fc":"#ebf3f7","ec":"#a9c0d0"})
    if j<len(labels)-1:
        b.annotate("",xy=(.5,y-.125),xytext=(.5,y-.045),xycoords="axes fraction",
                   arrowprops={"arrowstyle":"->","color":"#415e70"})
b.text(.5,.01,f"{arch['trainable']:,} trainable parameters · CPU FP32",ha="center",transform=b.transAxes)
ch=read(HOME,"data_chromosomes.tsv")
c.bar(ch.chrom.astype(str),ch.sites,color=COLORS[0])
c.bar_label(c.containers[0],padding=2)
c.set(ylim=(0,ch.sites.max()*1.22),xlabel="Chicken chromosome",ylabel="SV loci")
q=read(HOME,"data_histograms.tsv")
for label,group in q.groupby("measure"):
    d.stairs(group.sites, list(group.low)+[group.high.iloc[-1]],label=label,lw=1.7)
d.legend(frameon=False)
d.set(xlabel="Frequency or fraction",ylabel="SV loci per bin",yscale="symlog",xlim=(0,1))
finish(fig,axs.ravel(),HOME,"ChickenSV-Transformer · data and model")
