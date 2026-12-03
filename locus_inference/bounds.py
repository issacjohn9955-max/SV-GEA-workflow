"""Worst-case GLS effect bounds for unresolved diploid GT, without filling any calls."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.linalg import cholesky, qr, solve_triangular

from scan import ENV, distances, group_aggregation, gram_latent, structural_grams, zscore


def calculate(calls,legacy,pca,out):
    audit=pd.read_csv(calls/"allele_audit.tsv.gz",sep="\t",dtype={"chrom":str})
    dose=np.load(calls/"dosage.npy",mmap_mode="r")
    copies=np.load(calls/"allele_count.npy",mmap_mode="r")
    meta=pd.read_csv(legacy/"individual_design.tsv",sep="\t",index_col="id")
    group=pd.read_csv(legacy/"group_design.tsv",sep="\t",index_col="id")
    _,onehot=group_aggregation(meta,group)
    fixed=meta[[f"PC{i}" for i in range(1,6)]+["lon","lat"]].to_numpy()
    env=zscore(meta[ENV].to_numpy())
    marker=pd.read_csv(pca,sep="\t",usecols=["marker"]).marker
    gram,grams,_=structural_grams(dose,audit,marker)
    group_size=onehot.sum(axis=0)
    w=onehot.T/group_size[:,None]
    x=w@env
    d=distances(group)
    shape=.65*np.exp(-d/750)+.35*np.eye(len(d))+np.diag(18/group_size)
    eligible=audit.chrom.str.isdecimal()&audit.n_called.gt(0)&audit.variable&audit.mac.ge(10)&audit.haploid_calls.eq(0)
    output=[]
    for chrom,tab in audit[eligible].groupby("chrom",sort=False):
        z,_,_=gram_latent(gram-grams.get(chrom,0),fixed,20)
        nuisance=w@np.column_stack((fixed,z[:,:20]))
        design=np.column_stack((np.ones(len(d)),x,zscore(nuisance)))
        for j,f in enumerate((.0125,.0625,.175,.375)):
            maf=tab.mac/tab.allele_denominator
            selected=tab[np.digitize(maf,[.025,.10,.25])==j]
            rows=selected.index.to_numpy()
            if not len(rows):
                continue
            l=cholesky(2*f*(1-f)*shape+.025*np.eye(len(d)),lower=True)
            q,r=qr(solve_triangular(l,design,lower=True),mode="economic")
            a=solve_triangular(r,solve_triangular(l.T,q,lower=False).T)[1:6]
            gt=copies[rows].T
            # Track known ALT counts and unknown allele count separately.
            low=w@np.maximum(gt,0)
            high=low+2*(w@(gt<0))
            lo=np.maximum(a,0)@low+np.minimum(a,0)@high
            hi=np.maximum(a,0)@high+np.minimum(a,0)@low
            for index,e in enumerate(ENV):
                output.append(pd.DataFrame(dict(locus=selected.locus,environment=e,beta_min=lo[index],
                                                beta_max=hi[index],missing=1-selected.n_called/len(meta))))
    frame=pd.concat(output,ignore_index=True)
    frame["sign_identified"]=(frame.beta_min>0)|(frame.beta_max<0)
    frame["width"]=frame.beta_max-frame.beta_min
    out.mkdir(parents=True,exist_ok=True)
    frame.to_csv(out/"bounds.tsv.gz",sep="\t",index=False,compression="gzip")
    frame["missing_bin"]=pd.cut(frame.missing,[-.001,0,.025,.10,.25,1])
    frame.groupby("missing_bin",observed=True).agg(
        loci_by_environment=("locus","size"),median_width=("width","median"),
        sign_identified_fraction=("sign_identified","mean")).to_csv(out/"bounds_by_missing.tsv",sep="\t")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("calls",type=Path)
    p.add_argument("legacy",type=Path)
    p.add_argument("pca",type=Path)
    p.add_argument("out",type=Path)
    a=p.parse_args()
    calculate(a.calls,a.legacy,a.pca,a.out)
