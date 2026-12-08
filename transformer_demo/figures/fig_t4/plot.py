from pathlib import Path
import sys
import numpy as np
HOME=Path(__file__).resolve().parent
sys.path.insert(0,str(HOME.parent))
from style import COLORS, finish, plt, read

fig,axs=plt.subplots(2,2,figsize=(7.55,5.65),layout="constrained")
data=read(HOME,"representation_binned.tsv")
diagnostic=read(HOME,"representation_diagnostics.tsv")
methods={"gt_pca":"Standardized GT PCA","random":"Random encoder PCA","pretrained":"Pretrained encoder PCA"}
categories=sorted(data.population.unique())
for ax,(key,title) in zip(axs.ravel(),methods.items()):
    for j,k in enumerate(categories):
        q=data[(data.method==key)&(data.population==k)]
        ax.scatter(q.pc1,q.pc2,s=3.6*q.n,c=COLORS[j],alpha=.7,label=k,linewidths=.4,edgecolors="white")
    row=diagnostic[diagnostic.method==key].iloc[0]
    ax.set(xlabel="PC1",ylabel="PC2",title=f"{title} · macro-F1 {row.nearest_centroid_macro_f1:.2f}")
axs[0,0].legend(frameon=False,loc="best",markerscale=.65)
d=axs[1,1]
for j,key in enumerate(methods):
    q=diagnostic[diagnostic.method==key]
    d.bar(q.PC+(j-1)*.22,q.rho_missing,width=.21,color=COLORS[j],label=methods[key])
d.axhline(0,c=".5",lw=.6)
d.set(xlabel="Representation PC",ylabel="Spearman ρ with GT missingness",xticks=np.arange(1,6),title="Missingness diagnostic")
d.legend(frameon=False,fontsize=6)
finish(fig,axs.ravel(),HOME,"Genomic representations · held-out birds, binned scores")
