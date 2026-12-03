"""Observed-call IPW contrast on presampled incomplete ALT, for diagnostics only."""
import argparse
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.special import expit

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"locus_inference"))
from scan import ENV, distances, gram_latent, group_aggregation, structural_grams, zscore
from methods import gls_test
from validation import pooled_coefficients

CHROMS=("1","5","10","22")


def predict(features, outcomes, folds):
    logistic=np.ones_like(outcomes,dtype=float)
    for fold in np.unique(folds):
        train=folds!=fold
        z=zscore(features[train])
        x=np.column_stack((np.ones(train.sum()),z))
        y=outcomes[train]
        fit=pooled_coefficients(x,y)
        train_logit=x@fit
        # Penalized target-specific intercepts preserve shared slopes and shrink
        # unstable rates. Entire spatial blocks are outside fitting for each prediction.
        effect=np.zeros(y.shape[1])
        for _ in range(12):
            pi=np.clip(expit(train_logit[:,None]+effect),1e-5,1-1e-5)
            score=(y-pi).sum(axis=0)-2*effect
            step=score/((pi*(1-pi)).sum(axis=0)+2)
            effect+=step
            if np.max(abs(step))<1e-7:
                break
        ztest=(features[~train]-features[train].mean(axis=0))/np.maximum(features[train].std(axis=0,ddof=1),1e-12)
        test_logit=np.column_stack((np.ones((~train).sum()),ztest))@fit
        logistic[~train]=expit(test_logit[:,None]+effect)
    return logistic


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for key in ("calls","design","markers","raw-audit","output"):
        p.add_argument(f"--{key}",type=Path,required=True)
    a=p.parse_args()
    a.output.mkdir(parents=True,exist_ok=True)
    meta=pd.read_csv(a.design/"individual_design.tsv",sep="\t",index_col="id")
    groups=pd.read_csv(a.design/"group_design.tsv",sep="\t",index_col="id")
    audit=pd.read_csv(a.calls/"allele_audit.tsv.gz",sep="\t",dtype={"chrom":str})
    order=pd.read_csv(a.calls/"missingness_by_sample.tsv",sep="\t")
    if not np.array_equal(order["sample"],meta.index):
        raise ValueError("Sample order mismatch")
    d=np.load(a.calls/"dosage.npy",mmap_mode="r")
    gram,grams,_=structural_grams(d,audit,pd.read_csv(a.markers,sep="\t").marker)
    _,membership=group_aggregation(meta,groups)
    x=zscore(meta[ENV].to_numpy())
    cov=zscore(meta[[f"PC{i}" for i in range(1,6)]+["lon","lat"]].to_numpy())
    distance=distances(groups)
    blocks=pd.factorize(meta.block)[0]%5
    depths,qualities,totals=[],[],[]
    for file in sorted(a.raw_audit.glob("*.npz")):
        if file.stem in CHROMS or not file.stem.isdecimal():
            continue
        with np.load(file) as raw:
            idx=(raw["a1"]>=0)&(raw["a2"]>=0)
            count=idx.sum(axis=0)
            depths.append(((raw["dp"]>=5)&idx).sum(axis=0))
            qualities.append(((raw["gq"]>=20)&idx).sum(axis=0))
            totals.append(count)
    count=np.sum(totals,axis=0)
    ancillary=np.column_stack([np.sum(x,axis=0)/np.maximum(count,1) for x in (depths,qualities)])
    missing=1-audit.n_called/len(meta)
    strata=pd.cut(missing,[0,.025,.10,.25,1],labels=["low","moderate","high","very_high"])
    rng=np.random.default_rng(870204)
    records=[]
    for chrom in CHROMS:
        load=gram_latent(gram-grams[chrom],np.column_stack((x,cov)),20)[0][:,:20]
        z=np.column_stack((cov,load))
        eligible=(audit.chrom.eq(chrom)&audit.mac.ge(20)&audit.haploid_calls.eq(0))
        selected=[]
        for stratum in strata.cat.categories:
            ix=np.flatnonzero(eligible&strata.eq(stratum))
            selected.extend(rng.choice(ix,min(60,len(ix)),replace=False))
        dose=d[selected].T
        called=np.isfinite(dose)
        probability=predict(np.column_stack((x,cov,ancillary)),called,blocks)
        for j,index in enumerate(selected):
            ci=called[:,j]
            n=membership[ci].sum(axis=0)
            use=n>=3
            if use.sum()<55 or groups.loc[use,"block"].nunique()<12:
                continue
            transition=membership[ci][:,use].T
            avg=transition/n[use,None]
            actual=dose[ci,j]
            weights=1/np.clip(probability[ci,j],.10,1)
            yw=(transition@(weights*actual))/(transition@weights)
            y=np.column_stack((avg@actual,yw))
            spatial=distance[np.ix_(use,use)]
            f=audit.mac.iloc[index]/audit.allele_denominator.iloc[index]
            covariance=2*f*(1-f)*(.65*np.exp(-spatial/750)+.35*np.eye(use.sum())+
                                   np.diag(18/n[use]))+.025*np.eye(use.sum())
            pval,beta,half,df=gls_test(avg@x[ci],avg@z[ci],y,[covariance],np.zeros(2,int))
            for k,env in enumerate(ENV):
                records.append(dict(locus=audit.locus.iloc[index],environment=env,stratum=strata.iloc[index],
                    unweighted_beta=beta[k,0],ipw_beta=beta[k,1],unweighted_half_ci=half[k,0],
                    ipw_half_ci=half[k,1],unweighted_diagnostic_p=pval[k,0],ipw_diagnostic_p=pval[k,1],
                    n=int(ci.sum()),groups=int(use.sum()),df=df,
                    ess=weights.sum()**2/(weights**2).sum(),
                    clipped_called=(probability[ci,j]<.10).mean(),
                    brier=((probability[:,j]-ci)**2).mean()))
    results=pd.DataFrame(records)
    results["sign_change"]=results.unweighted_beta*results.ipw_beta<0
    results["delta"]=abs(results.unweighted_beta-results.ipw_beta)
    results["ess_fraction_of_calls"]=results.ess/results.n
    results.to_csv(a.output/"ipw_observed.tsv.gz",sep="\t",index=False,compression={"method":"gzip","mtime":0})
    results.groupby("stratum").agg(alts=("locus","nunique"),median_abs_delta=("delta","median"),
        sign_change=("sign_change","mean"),median_brier=("brier","median"),
        median_ess_ratio=("ess_fraction_of_calls","median"),max_clipping_fraction=("clipped_called","max")
        ).to_csv(a.output/"ipw_observed_summary.tsv",sep="\t")


if __name__=="__main__":
    main()
