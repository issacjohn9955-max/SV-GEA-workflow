"""Apply prespecified genotype-odds shifts to unresolved group ALT frequencies."""
import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.special import expit, logit

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"locus_inference"))
from scan import ENV, distances, gram_latent, group_aggregation, structural_grams, zscore
from methods import gls_test

ODDS=(1/3,1/2,2/3,1,1.5,2,3)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for key in ("calls","design","markers","output"):
        p.add_argument(f"--{key}",type=Path,required=True)
    a=p.parse_args()
    a.output.mkdir(parents=True,exist_ok=True)
    meta=pd.read_csv(a.design/"individual_design.tsv",sep="\t",index_col="id")
    groups=pd.read_csv(a.design/"group_design.tsv",sep="\t",index_col="id")
    audit=pd.read_csv(a.calls/"allele_audit.tsv.gz",sep="\t",dtype={"chrom":str})
    sample=pd.read_csv(a.calls/"missingness_by_sample.tsv",sep="\t")
    if not np.array_equal(meta.index,sample["sample"]):
        raise ValueError("Sample order mismatch")
    dose=np.load(a.calls/"dosage.npy",mmap_mode="r")
    markers=pd.read_csv(a.markers,sep="\t",usecols=["marker"]).marker
    gram,grams,_=structural_grams(dose,audit,markers)
    avg,indicator=group_aggregation(meta,groups)
    counts=indicator.sum(axis=0)
    x=avg@zscore(meta[ENV].to_numpy())
    fixed=zscore(meta[[f"PC{i}" for i in range(1,6)]+["lon","lat"]].to_numpy())
    distance=distances(groups)
    covariance=.65*np.exp(-distance/750)+.35*np.eye(len(distance))+np.diag(18/counts)
    rng=np.random.default_rng(415881)
    fractions=1-audit.n_called/len(meta)
    strata=pd.cut(fractions,[0,.025,.10,.25,1],labels=["low","moderate","high","very_high"])
    records=[]
    for chrom in ("1","5","10","22"):
        latent=gram_latent(gram-grams[chrom],np.column_stack((zscore(meta[ENV].to_numpy()),fixed)),20)[0][:,:20]
        z=avg@np.column_stack((fixed,latent))
        for stratum in strata.cat.categories:
            eligible=np.flatnonzero((audit.chrom.eq(chrom)&audit.mac.ge(20)&strata.eq(stratum)&
                                     audit.haploid_calls.eq(0)).to_numpy())
            if len(eligible)==0:
                continue
            rows=rng.choice(eligible,min(len(eligible),70),replace=False)
            gt=dose[rows].T
            observed=indicator.T@np.isfinite(gt)
            alt=indicator.T@np.nan_to_num(gt)
            # Smoothed observed group baseline uses one pseudo-count per allele.
            # The assumed log-odds tilt differs along each observed climate gradient.
            smoothed=(alt+1)/(2*observed+2)
            missing=counts[:,None]-observed
            maf=audit.mac.iloc[rows]/audit.allele_denominator.iloc[rows]
            bins=np.digitize(maf,[.025,.10,.25])
            shapes=[2*f*(1-f)*covariance+.025*np.eye(len(distance)) for f in (.0125,.0625,.175,.375)]
            for j,name in enumerate(ENV):
                x_shift=np.clip(x[:,j],-2,2)
                for odds in ODDS:
                    p_missing=expit(logit(smoothed)+np.log(odds)*x_shift[:,None])
                    outcome=(alt+2*missing*p_missing)/counts[:,None]
                    p,b,half,df=gls_test(x,z,outcome,shapes,bins)
                    records.append(pd.DataFrame(dict(locus=audit.locus.iloc[rows].to_numpy(),
                        chrom=chrom,stratum=stratum,missing_fraction=fractions.iloc[rows].to_numpy(),
                        environment=name,odds_ratio_per_sd=odds,beta=b[j],low=b[j]-half[j],high=b[j]+half[j],
                        diagnostic_p=p[j],df=df)))
    frame=pd.concat(records,ignore_index=True)
    baseline=frame[frame.odds_ratio_per_sd.eq(1)][["locus","environment","beta","diagnostic_p"]]
    frame=frame.merge(baseline,on=["locus","environment"],validate="m:1",suffixes=("","_base"))
    frame["sign_changed"]=frame.beta*frame.beta_base<0
    frame["nominal_p05_changed"]=frame.diagnostic_p.lt(.05)!=frame.diagnostic_p_base.lt(.05)
    frame["effect_shift"]=abs(frame.beta-frame.beta_base)
    frame.to_csv(a.output/"pattern_mixture.tsv.gz",sep="\t",compression={"method":"gzip","mtime":0},index=False)
    frame.groupby(["stratum","odds_ratio_per_sd"],observed=True).agg(
        locus_environment=("locus","size"),sign_change=("sign_changed","mean"),
        nominal_p05_change=("nominal_p05_changed","mean"),
        median_abs_effect_shift=("effect_shift","median")).to_csv(a.output/"pattern_summary.tsv",sep="\t")


if __name__=="__main__":
    main()
