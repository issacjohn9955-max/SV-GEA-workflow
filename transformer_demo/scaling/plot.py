"""Make research figures from actual training and locked paired outcomes."""
import json
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parent/"figures"))
from style import COLORS, finish, plt, pd

LEVELS = ("v0.1","Medium","Large")
TRANSFORMER = ("T_v01","T_medium","T_large")
DONOR = ("B1_v01","B1_medium","B1_large")
SHORT = dict(zip(TRANSFORMER+DONOR,("T 48k","T 104k","T 181k","B1 64","B1 128","B1 256")))


def read(name):
    return pd.read_csv(ROOT/"results"/f"{name}.tsv",sep="\t")


def draw_joint():
    history = [pd.read_csv(ROOT.parent/"logs/main_T1.tsv",sep="\t").rename(columns={
        "wall_seconds":"time_seconds","peak_rss_mib":"rss_mib"}).assign(scale="v0.1")]
    history += [pd.read_csv(ROOT/"logs"/f"{key}.tsv",sep="\t").assign(scale=label)
                for key,label in zip(("medium","large"),LEVELS[1:],strict=True)]
    metrics = read("metrics").set_index("model")
    cis = read("bootstrap").set_index(["model","metric"])
    ops = read("thresholds").query("target=='strict'").set_index("model")
    specs = [json.loads((ROOT.parent/"results/main_T1_training.json").read_text())]
    specs += [json.loads((ROOT/"results"/f"{n}_train.json").read_text()) for n in ("medium","large")]
    param=np.array([r["parameters"] for r in specs])
    fig,axes=plt.subplots(2,2,figsize=(7.8,5.7),layout="constrained")
    a,b,c,d=axes.flat
    tags = [f"{p/1000:.0f}k" for p in param]
    ce = metrics.loc[list(TRANSFORMER), ["validation_ce","test_ce"]]
    a.plot(param,ce.validation_ce,"o-",c=COLORS[0],label="Common validation")
    a.plot(param,ce.test_ce,"s--",c=COLORS[3],label="Locked test")
    a.set(xscale="log",xticks=param,xticklabels=tags,xlabel="Trainable parameters",
          ylabel="Cross-entropy (nats)",title="Identical scored GT within each split")
    a.legend(frameon=False)
    a.minorticks_off()
    for j, (names, caption) in enumerate(((TRANSFORMER,"Transformer"),(DONOR,"Local donor"))):
        for i,name in enumerate(names):
            point = 100*metrics.loc[name,"accuracy"]
            it = cis.loc[(name,"accuracy")]
            b.errorbar(i+(-.09 if j==0 else .09),point,
                       yerr=[[max(0.,point-100*it.low)],[max(0.,100*it.high-point)]],
                       fmt="o" if not j else "s",c=COLORS[j],ms=3.5,capsize=2,label=caption if i==0 else None)
    b.legend(frameon=False,loc="lower center",ncol=2)
    b.set(xticks=range(3),xticklabels=LEVELS,ylabel="Test concordance (%)",title="Matched donor resources at each level")
    for j,names in enumerate((TRANSFORMER,DONOR)):
        for i,name in enumerate(names):
            row=ops.loc[name]
            c.scatter(i+(-.09 if j==0 else .09),row.test_coverage*100,s=30,
                      c=COLORS[j] if row.meets_test_targets else "none",edgecolors=COLORS[j],marker="o" if not j else "s")
    c.set(xticks=range(3),xticklabels=LEVELS,ylabel="Accepted test masks (%)",
          title="Strict validation rule · filled = both test targets met")
    minutes = [t.time_seconds.sum()/60 for t in history]
    d.bar(LEVELS,minutes,color=COLORS[:3],alpha=.85)
    d.bar_label(d.containers[0],fmt="%.1f",padding=2)
    d.set(ylim=(0,max(minutes)*1.24),ylabel="Training wall time (min)",title="Allocated CPU exposure varies by run")
    data=ROOT/"figures"/"joint"
    data.mkdir(exist_ok=True,parents=True)
    finish(fig,axes.ravel(),data,"ChickenSV · joint scaling trajectory")
    for key,table in (("metrics",metrics.reset_index()),("bootstrap",cis.reset_index()),("thresholds",ops.reset_index()),
                      ("training",pd.concat(history,ignore_index=True))):
        table.to_csv(data/(key+".tsv"),sep="\t",index=False)


def draw_errors():
    delta=read("paired_deltas")
    stats=read("strata")
    names=[("T_medium","T_v01"),("T_large","T_medium"),("T_large","T_v01"),
           ("T_large","B1_v01"),("T_large","B1_large")]
    fig, axes=plt.subplots(2,2,figsize=(8.2,5.6),layout="constrained")
    a,b,c,d=axes.flat
    for index,(ax,key) in enumerate(((a,"accuracy"),(b,"nrc"))):
        for y,(left,right) in enumerate(names):
            q=delta[(delta.model==left)&(delta.reference==right)&(delta.metric==key)].iloc[0]
            ax.plot([100*q.lo,100*q.hi],[y,y],c=COLORS[index])
            ax.scatter(100*q.delta,y,s=17,c=COLORS[index])
        ax.axvline(0,c=".55",lw=.7)
        ax.set(yticks=range(len(names)),yticklabels=[f"{SHORT[l]} − {SHORT[r]}" for l,r in names],
               xlabel=f"Paired {'concordance' if key=='accuracy' else 'NRC'} difference (pp)",
               title="95% kinship-component intervals")
    mechanisms=["random05","random15","random30","block15","structured15"]
    for i,name in enumerate(TRANSFORMER):
        q=stats[(stats.dimension=="mechanism")&(stats.model==name)].set_index("level").loc[mechanisms]
        c.plot(range(5),q.nrc*100,"o-",ms=3.5,c=COLORS[i],label=SHORT[name])
    c.legend(frameon=False,ncol=3)
    c.set(xticks=range(5),xticklabels=["R05","R15","R30","Block","Structured"],ylabel="Test NRC (%)",title="Same artificial masks")
    curves=read("curves")
    for i,name in enumerate((*TRANSFORMER,"B1_large")):
        q=curves[(curves.model==name)&(curves.accepted>=200)].sort_values("coverage")
        d.plot(q.coverage*100,q.accuracy*100,c=COLORS[i],label=SHORT[name])
    d.set(xlabel="Accepted test masks (%)",ylabel="Test concordance (%)",title="Descriptive risk–coverage curves")
    d.legend(frameon=False,ncol=2)
    data=ROOT/"figures"/"errors"
    data.mkdir(exist_ok=True,parents=True)
    finish(fig,axes.ravel(),data,"ChickenSV · model gains and remaining errors")
    for key,table in (("paired_deltas",delta),("strata",stats),("curves",curves)):
        table.to_csv(data/(key+".tsv"),sep="\t",index=False)


def draw_training():
    data=ROOT/"figures"/"training"
    data.mkdir(exist_ok=True,parents=True)
    history=pd.read_csv(ROOT/"figures/joint/training.tsv",sep="\t")
    fig,axes=plt.subplots(2,2,figsize=(7.8,5.7),layout="constrained")
    a,b,c,d=axes.flat
    for i,name in enumerate(LEVELS):
        t=history[history.scale==name].sort_values("epoch")
        a.plot(t.epoch,t.train_loss,"o-",c=COLORS[i],ms=3,label=name)
        b.plot(t.epoch,t.val_loss,"s-",c=COLORS[i],ms=3,label=name)
        c.plot(t.time_seconds.cumsum()/60,t.val_loss,"o-",c=COLORS[i],ms=3,label=name)
        cpu=t.process_cpu_seconds if i==0 else t.cpu_seconds
        d.plot(t.epoch,cpu/t.time_seconds,"o-",c=COLORS[i],ms=3,label=name)
    a.set(xlabel="Epoch",ylabel="Training cross-entropy (nats)",title="Stochastic training masks")
    b.set(xlabel="Epoch",ylabel="Validation cross-entropy (nats)",title="Checkpoint selection within each scale")
    c.set(xlabel="Wall clock (min)",ylabel="Validation cross-entropy (nats)",title="Timing is hardware- and thread-dependent")
    d.set(xlabel="Epoch",ylabel="Process CPU s / wall s",title="Mean active CPU equivalents")
    a.legend(frameon=False)
    finish(fig,axes.ravel(),data,"ChickenSV · training trajectories and resource use")
    history.to_csv(data/"training.tsv",sep="\t",index=False)


if __name__=="__main__":
    draw_joint()
    draw_errors()
    draw_training()
