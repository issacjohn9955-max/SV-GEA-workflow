"""Build an all-ALT traceability table; label descriptive missingness associations."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

FEATURES=["bio3","bio15","bio18","wind","srad","lon","lat"]+[f"PC{i}" for i in range(1,11)]


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("catalog","calls","eligibility","design","output"):
        p.add_argument(f"--{name}",type=Path,required=True)
    a=p.parse_args()
    a.output.mkdir(parents=True,exist_ok=True)
    src=pd.read_csv(a.catalog,sep="\t",dtype={"chrom":str})
    panel=pd.read_csv(a.eligibility,sep="\t",dtype={"chrom":str})
    key=["locus","chrom","position","alt_index"]
    if not src[key].equals(panel[key]):
        raise ValueError("Eligibility rows do not match the source ALT catalog")
    meta=pd.read_csv(a.design,sep="\t")
    order=pd.read_csv(a.calls/"missingness_by_sample.tsv",sep="\t")
    if not np.array_equal(meta.id,order["sample"]):
        raise ValueError("Sample order mismatch")
    columns=["locus","record_id","ref","alt","end","rda_eligible"]
    full=panel.merge(src[columns],on="locus",validate="1:1")
    d=np.load(a.calls/"dosage.npy",mmap_mode="r")
    full["maf"]=full.mac/full.allele_denominator
    full["remaining_missing_fraction"]=1-full.n_called/d.shape[1]
    testable=full.group_gls_status.eq("eligible")|full.individual_status.eq("eligible")
    full["evidence_tier"]=np.where(testable,3,4)
    full["significance_status"]="production_pending"
    full["sv_length_delta"]=full.alt.str.len()-full.ref.str.len()
    full["sequence_class"]=np.select([full.sv_length_delta.gt(0),full.sv_length_delta.lt(0)],
                                     ["longer_ALT","shorter_ALT"],default="equal_length")
    features=np.column_stack((meta[FEATURES],order.observed_DP5,order.observed_GQ20))
    features-=features.mean(axis=0)
    features/=np.sqrt((features**2).sum(axis=0))
    evidence=np.full((len(full),features.shape[1]),np.nan)
    for lo in range(0,len(full),2048):
        hi=min(lo+2048,len(full))
        missing=(~np.isfinite(d[lo:hi])).astype(float)
        missing-=missing.mean(axis=1,keepdims=True)
        denom=np.sqrt((missing**2).sum(axis=1,keepdims=True))
        evidence[lo:hi]=np.divide(missing@features,denom,out=np.full((hi-lo,features.shape[1]),np.nan),
                                  where=denom>0)
    names=FEATURES+["observed_DP5_proxy","observed_GQ20_proxy"]
    for name,column in zip(names,evidence.T,strict=True):
        full[f"missing_pearson_{name}"]=column
    full.to_csv(a.output/"alt_traceability.tsv.gz",sep="\t",index=False,
                float_format="%.7g",compression={"method":"gzip","mtime":0})
    full.groupby(["chrom","evidence_tier"]).size().rename("alts").to_csv(a.output/"evidence_by_chromosome.tsv",sep="\t")
    full.groupby("sequence_class").agg(alts=("locus","size"),mean_raw_missing=("original_missing_fraction","mean"),
        mean_remaining_missing=("remaining_missing_fraction","mean")).to_csv(a.output/"missing_by_sequence_class.tsv",sep="\t")


if __name__=="__main__":
    main()
