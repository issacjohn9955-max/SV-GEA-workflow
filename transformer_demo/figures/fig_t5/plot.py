from pathlib import Path
import sys
import numpy as np
HOME=Path(__file__).resolve().parent
sys.path.insert(0,str(HOME.parent))
from style import COLORS, finish, plt, read

fig, axs=plt.subplots(2,2,figsize=(7.55,5.65),layout="constrained")
a,b,c,d=axs.flat
mat=np.load(HOME/"data/attention_matrices.npz")
win=read(HOME,"attention_windows.tsv")
corr=read(HOME,"attention_correlations.tsv")
i=int(np.flatnonzero(win.chromosome==22)[0])
w=mat["weights"][i].mean(axis=(0,1))
ld=mat["ld"][i]
dist=mat["distance"][i]
im=a.imshow(w,cmap="magma",interpolation="nearest")
fig.colorbar(im,ax=a,pad=.03,shrink=.8,label="Mean weight")
im=b.imshow(ld,cmap="viridis",vmin=0,vmax=1,interpolation="nearest")
fig.colorbar(im,ax=b,pad=.03,shrink=.8,label="Dosage LD, r²")
a.set(title=f"Chr22 · window {int(win.window[i])} · {int(win.birds[i])} birds",xlabel="Key SV rank",ylabel="Query SV rank")
b.set(title="Same window and held-out birds",xlabel="SV rank",ylabel="SV rank")
keep=np.triu(dist>0,1)
c.scatter(dist[keep],((w+w.T)/2)[keep],s=5,c=COLORS[0],alpha=.27,rasterized=True,linewidths=0)
c.set(xscale="log",xlabel="Distance (bp)",ylabel="Symmetric attention weight")
for j,(chrom,q) in enumerate(corr.groupby("chromosome")):
    d.scatter(q.rho_distance,q.rho_ld,c=COLORS[j],label=f"Chr{chrom}",s=25,alpha=.78)
d.axhline(0,color=".6",lw=.7); d.axvline(0,color=".6",lw=.7)
d.set(xlabel="Spearman ρ (distance)",ylabel="Spearman ρ (LD r²)",title="Every layer × head in 4 fixed windows")
d.legend(frameon=False,ncol=2)
finish(fig,axs.ravel(),HOME,"Attention weights and observed dosage LD")
