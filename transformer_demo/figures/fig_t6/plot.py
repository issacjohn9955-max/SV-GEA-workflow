from pathlib import Path
import sys
import numpy as np
HOME=Path(__file__).resolve().parent
sys.path.insert(0,str(HOME.parent))
from style import COLORS, finish, plt, read

fig, axs=plt.subplots(2,2,figsize=(7.55,5.5),layout="constrained")
a,b,c,d=axs.flat
metrics=read(HOME,"environment_oof_metrics.tsv")
bins=read(HOME,"environment_oof_binned.tsv")
folds=read(HOME,"environment_fold_metrics.tsv")
variables=["bio1","bio3","bio15","bio18"]
models=list(metrics.model.unique())
for j,(m,q) in enumerate(metrics.groupby("model",sort=False)):
    t=q.set_index("variable").loc[variables]
    a.plot(range(4),t.r2,"o-",ms=3,label=m,c=COLORS[j])
for j,m in enumerate(["Geography","Geo+Pretrained"]):
    q=bins[(bins.model==m)&(bins.variable=="bio1")]
    b.plot(q.observed_mean,q.predicted_mean,"o-",ms=3,c=COLORS[j*3],label=m)
    f=folds[(folds.model==m)&(folds.variable=="bio1")]
    c.bar(f.fold+(j-.5)*.3,f.mean_residual,width=.3,color=COLORS[j*3],label=m)
    b.legend(frameon=False)
values=bins[(bins.variable=="bio1")&bins.model.isin(["Geography","Geo+Pretrained"])]
low=min(values.observed_mean.min(),values.predicted_mean.min())
high=max(values.observed_mean.max(),values.predicted_mean.max())
b.plot([low,high],[low,high],":",color=".45",lw=.7)
a.axhline(0,c=".6",lw=.7)
a.set(xticks=range(4),xticklabels=[v.upper() for v in variables],ylabel="OOF R²")
a.legend(frameon=False,ncol=2,fontsize=6)
b.set(xlabel="Observed bin mean (°C)",ylabel="OOF prediction bin mean (°C)",title="BIO1 · 8 bins of held-out groups")
c.axhline(0,c=".6",lw=.7)
c.set(xticks=range(3),xlabel="Held-out fold",ylabel="Mean observed − predicted (°C)",title="BIO1 residual bias")
q=metrics[metrics.model=="Geo+Pretrained"].set_index("variable").loc[variables]
base=metrics[metrics.model=="Geography"].set_index("variable").loc[variables]
pct=100*q.delta_rmse_vs_geography/base.rmse
d.bar(range(4),pct,color=[COLORS[2] if p<0 else COLORS[1] for p in pct])
d.axhline(0,c=".6",lw=.7)
d.set(xticks=range(4),xticklabels=[v.upper() for v in variables],ylabel="RMSE change vs geography (%)",title="After adding pretrained features")
finish(fig,axs.ravel(),HOME,"Strict spatial transfer · 84 groups across 34 blocks")
