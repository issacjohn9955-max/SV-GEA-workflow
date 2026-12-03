"""Summarize observed genotype availability against environment and population structure."""
import argparse
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.linalg import qr

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"parameter_selection"))
from lfmm_diagnostics import group_aggregation, zscore


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for arg in ("calls","legacy","out"):
        p.add_argument(f"--{arg}",type=Path,required=True)
    a=p.parse_args()
    original=np.load(a.calls/"ploidy.npy",mmap_mode="r")
    audit=pd.read_csv(a.calls/"allele_audit.tsv.gz",sep="\t")
    meta=pd.read_csv(a.legacy/"individual_design.tsv",sep="\t",index_col="id")
    groups=pd.read_csv(a.legacy/"group_design.tsv",sep="\t",index_col="id")
    avg,_=group_aggregation(meta,groups)
    names=["bio3","bio15","bio18","wind","srad"]
    covs=[f"PC{i}" for i in range(1,6)]+["lon","lat"]
    q,_=qr(np.column_stack((np.ones(len(groups)),zscore(groups[covs].to_numpy()))),mode="economic")
    x=zscore(groups[names].to_numpy())
    x-=q@(q.T@x)
    x/=np.linalg.norm(x,axis=0)
    out=np.full((len(audit),len(names)),np.nan)
    for start in range(0,len(audit),2500):
        hi=min(start+2500,len(audit))
        miss=avg@(original[start:hi].T==0)
        miss-=q@(q.T@miss)
        norm=np.linalg.norm(miss,axis=0)
        out[start:hi]=np.divide((x.T@miss).T,norm[:,None],
                                 out=np.full_like(out[start:hi],np.nan),where=norm[:,None]>1e-12)
    a.out.mkdir(parents=True,exist_ok=True)
    columns=["locus","chrom","legacy_status","original_missing_fraction","imputed_fraction"]
    result=audit[columns].join(pd.DataFrame(out,columns=names))
    result.to_csv(a.out/"association_with_missingness.tsv.gz",index=False,sep="\t",compression="gzip")
    result["missing_bin"]=pd.cut(result.original_missing_fraction,
                                 [-.00001,0,.025,.10,.25,1],include_lowest=True)
    report=result.groupby("missing_bin",observed=True)[names].agg(
        ["count",lambda x:np.nanmedian(abs(x)),lambda x:np.nanquantile(abs(x),.95)])
    report.columns=[f"{name}_{metric}" for name in names for metric in ("n","median_abs_r","p95_abs_r")]
    report.to_csv(a.out/"availability_correlation.tsv",sep="\t")


if __name__=="__main__":
    main()
