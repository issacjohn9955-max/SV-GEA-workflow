from pathlib import Path
import sys
HOME=Path(__file__).resolve().parent
sys.path.insert(0,str(HOME.parent))
from style import COLORS, finish, plt, read

fig, axs=plt.subplots(2,2,figsize=(7.55,5.2),layout="constrained")
a,b,c,d=axs.flat
for j,name in enumerate(["T1","B2","T_no_bp"]):
    t=read(HOME,f"main_{name}.tsv")
    a.plot(t.epoch,t.val_loss,"o-",ms=3,c=COLORS[j],label=name+" val.")
    a.plot(t.epoch,t.train_loss,"--",c=COLORS[j],alpha=.65,label=name+" train")
    b.plot(t.epoch,100*t.val_accuracy,"o-",ms=3,c=COLORS[j],label=name)
    b.plot(t.epoch,100*t.val_nrc,"--",c=COLORS[j])
    if j==0:
        c.plot(t.epoch,t.lr,"o-",c=COLORS[3],ms=3)
        twin=c.twinx()
        twin.plot(t.epoch,t.grad_norm,"s--",c=COLORS[1],ms=3)
        twin.set_ylabel("Gradient norm, pre-clip",color=COLORS[1])
    d.plot(t.epoch,t.token_slots/t.wall_seconds/1000,"o-",ms=3,c=COLORS[j],label=f"{name} · {t.peak_rss_mib.max():.0f} MiB")
a.set(xlabel="Epoch",ylabel="Cross-entropy (natural log)")
a.legend(frameon=False,ncol=2)
b.set(xlabel="Epoch",ylabel="Validation score (%)",title="Solid: concordance · dashed: NRC")
b.legend(frameon=False)
c.set(xlabel="Epoch",ylabel="End-of-epoch learning rate")
d.set(xlabel="Epoch",ylabel="Training slots / wall s (thousands)",title="Legend includes process peak RSS")
d.legend(frameon=False)
finish(fig,axs.ravel(),HOME,"Masked-genotype pretraining")
