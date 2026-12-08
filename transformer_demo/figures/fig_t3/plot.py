from pathlib import Path
import sys
import numpy as np
HOME=Path(__file__).resolve().parent
sys.path.insert(0,str(HOME.parent))
from style import MODEL_COLOR, MODEL_LABEL, finish, plt, read

fig, axs=plt.subplots(3,2,figsize=(7.55,7.05),layout="constrained")
a,b,c,d,e,f=axs.flat
models=["B0","B1","B2","T1"]
metrics=read(HOME,"main_metrics.tsv").set_index("model").loc[models]
ci=read(HOME,"main_bootstrap.tsv")
for j,(key,title) in enumerate([("accuracy","Concordance"),("nrc","NRC"),("macro_f1","Macro-F1")]):
    for i,m in enumerate(models):
        x=j+(i-1.5)*.16
        v=metrics.loc[m,key]
        interval=ci[(ci.model==m)&(ci.metric==key)].iloc[0]
        a.plot([x,x],100*np.array([interval.low,interval.high]),color=MODEL_COLOR[m],lw=1)
        a.plot(x,100*v,"o",ms=4,color=MODEL_COLOR[m])
a.set(xticks=[0,1,2],xticklabels=["Concord.","NRC","Macro-F1"],ylabel="Score (%)",title="95% component bootstrap intervals")
curve=read(HOME,"main_coverage_test.tsv")
reliability=read(HOME,"main_reliability.tsv")
thresholds=read(HOME,"main_thresholds.tsv")
strata=read(HOME,"main_strata.tsv")
mechanisms=["random05","random15","random30","block15","structured15"]
for m in models:
    cc=curve[(curve.model==m)&(curve.accepted>=200)].sort_values("coverage")
    b.plot(100*cc.coverage,100*cc.accuracy,c=MODEL_COLOR[m],label=MODEL_LABEL[m])
    q=reliability[reliability.model==m]
    d.plot(q.mean_p,q.accuracy,"o-",ms=3,c=MODEL_COLOR[m])
    st=strata[(strata.model==m)&(strata.dimension=="mechanism")].set_index("level").loc[mechanisms]
    c.plot(np.arange(5),100*st.nrc,"o-",ms=4,color=MODEL_COLOR[m])
    sc=thresholds[thresholds.model==m].set_index("target")
    f.scatter([m],100*sc.loc["strict","test_coverage"],marker="D",s=30,color=MODEL_COLOR[m])
    f.scatter([m],100*sc.loc["exploratory","test_coverage"],marker="o",s=42,facecolor="none",edgecolor=MODEL_COLOR[m])
d.plot([.3,1],[.3,1],"--",lw=.7,color=".5")
b.set(xlabel="Accepted masked calls (%)",ylabel="Concordance (%)",title="Test curve · ≥200 accepted")
b.legend(frameon=False,ncol=2)
c.set(xticks=range(5),xticklabels=["R05","R15","R30","Block","Structured"],ylabel="NRC (%)")
d.set(xlabel="Mean calibrated p(max)",ylabel="Observed concordance",title="Reliability · occupied bins")
cm=read(HOME,"main_confusion.tsv")
mat=cm[cm.model=="T1"].pivot(index="observed",columns="predicted",values="n").to_numpy()
fr=mat/mat.sum(1,keepdims=True)
im=e.imshow(fr,cmap="Blues",vmin=0,vmax=1)
for yy,xx in np.ndindex(mat.shape):
    e.text(xx,yy,f"{fr[yy,xx]:.1%}",ha="center",va="center",color="white" if fr[yy,xx]>.5 else "#172e43")
e.set(xticks=range(3),yticks=range(3),xlabel="Predicted dosage",ylabel="Observed dosage",title="T1 row-normalized confusion")
f.set(xlabel="Model",ylabel="Accepted masked calls (%)",title="Validation-selected operating points")
from matplotlib.lines import Line2D
f.legend(handles=[Line2D([],[],marker="D",ls="",color=".3",label="96.9% / 80% NRC"),
                  Line2D([],[],marker="o",ls="",mfc="none",color=".3",label="90% / 60% NRC")],frameon=False)
finish(fig,axs.ravel(),HOME,f"Paired imputation benchmark · {int(metrics.n.iloc[0]):,} test masks")
