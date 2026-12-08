from pathlib import Path
import sys
import numpy as np
HOME=Path(__file__).resolve().parent
sys.path.insert(0,str(HOME.parent))
from style import COLORS, MODEL_LABEL, finish, plt, read

m=read(HOME,"main_metrics.tsv").set_index("model")
ci=read(HOME,"main_bootstrap.tsv")
s=read(HOME,"main_strata.tsv")
fig,axs=plt.subplots(2,2,figsize=(7.55,5.65),layout="constrained")
a,b,c,d=axs.flat
controls=["B0","B1","B2","T_no_bp","T_context_shuffled"]
for j,key in enumerate(["accuracy","nrc"]):
    ax=(a,b)[j]
    for i,name in enumerate(controls):
        row=ci[(ci.model=="T1_minus_"+name)&(ci.metric==key)].iloc[0]
        point=m.loc["T1",key]-m.loc[name,key]
        ax.plot(100*np.array([row.low,row.high]),[i,i],color=COLORS[j],lw=1.1)
        ax.scatter(100*point,i,color=COLORS[j],zorder=3)
    ax.axvline(0,color=".5",lw=.65)
    ax.set(yticks=range(len(controls)),yticklabels=[MODEL_LABEL[x] for x in controls],
           xlabel=f"T1 minus comparator · {'concordance' if j==0 else 'NRC'} (pp)",title="Paired component bootstrap · 95% CI")
x=s[(s.model=="T1")&(s.dimension=="maf")].copy()
x["order"]=x.level.str.extract(r", ([\d.]+)").astype(float)
x=x.sort_values("order")
c.plot(range(len(x)),100*x.nrc,"o-",color=COLORS[2])
c.plot(range(len(x)),100*x.accuracy,"s--",color=COLORS[0])
c.set(xticks=range(len(x)),xticklabels=[f"≤{v:g}" for v in x.order],xlabel="Training MAF bin upper endpoint",
      ylabel="Test score (%)",title="T1 · concordance (dash), NRC (solid)")
m=read(HOME,"main_confusion.tsv")
m=m[m.model=="T1"].pivot(index="observed",columns="predicted",values="n")
denom=m.sum(axis=1)
wrong=m.copy()
for k in range(3):
    wrong.loc[k,k]=0
im=d.imshow(wrong.to_numpy()/denom.to_numpy()[:,None],vmin=0,vmax=.8,cmap="Oranges")
for i,j in np.ndindex(3,3):
    d.text(j,i,"—" if i==j else f"{int(wrong.iloc[i,j]):,}",ha="center",va="center",fontsize=7)
d.set(xticks=range(3),yticks=range(3),xlabel="Predicted dosage",ylabel="Observed dosage",
      title="Observed miscalls · cell labels are counts")
finish(fig,axs.ravel(),HOME,"Ablation and observed failure modes")
