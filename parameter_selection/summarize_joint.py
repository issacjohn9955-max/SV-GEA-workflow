"""Summarize joint PC × K diagnostic calibration and association stability."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--joint",type=Path,required=True)
    parser.add_argument("--output",type=Path,required=True)
    args=parser.parse_args()
    s = pd.read_csv(args.joint/"spatial_simulations.tsv",sep="\t")
    o = pd.read_csv(args.joint/"observed.tsv",sep="\t")
    columns=["fpr_05","gc_fpr_05","gc_fpr_01","gc_fpr_001","gc_fpr_0001","gc_any_bh",
             "injection_matched_power","injection_direction_accuracy","injection_beta_rmse"]
    a=s.groupby(["pc","k"])[columns].mean()
    obs=o.groupby(["pc","k"]).agg(
        observed_lambda_min=("raw_lambda","min"),observed_lambda_max=("raw_lambda","max"),
        residual_moran_median=("residual_moran_median","median"),
        residual_pc_rms=("residual_pc11_20_rms","median"),
        residual_genotype_fraction=("res_genotype_fraction","median"),
        residual_df=("residual_df","min"),condition=("condition","max"),testable=("tested","min"),
    )
    combined = a.join(obs)
    combined["diagnostic_reference_05"] = .05
    # Descriptive threshold for rejecting a seriously miscalibrated candidate.
    # Passing this screen alone could not authorize production.
    combined["global_null_tail_fails"] = combined.gc_any_bh > .10
    args.output.mkdir(parents=True,exist_ok=True)
    combined.to_csv(args.output/"joint_summary.tsv",sep="\t")
    s.groupby(["pc","k","spatial_range_km"])[columns].mean().to_csv(args.output/"joint_by_range.tsv",sep="\t")
    pairs = [((5,5),(5,20)),((5,18),(5,20)),((5,20),(5,22)),((5,20),(5,30)),
             ((5,20),(10,20)),((5,22),(10,22))]
    results=[]
    for p1,p2 in pairs:
        for env in o.environment.unique():
            a,b=[np.load(args.joint/f"effect_pc{p}_k{k}_{env}.npz") for p,k in (p1,p2)]
            loci,i,j=np.intersect1d(a["loci"],b["loci"],assume_unique=True,return_indices=True)
            beta_a,beta_b=a["beta"][i],b["beta"][j]
            sig_a,sig_b=a["q"][i]<.05,b["q"][j]<.05
            results.append(dict(pc_a=p1[0],k_a=p1[1],pc_b=p2[0],k_b=p2[1],environment=env,
                                common=len(loci),effect_spearman=spearmanr(beta_a,beta_b).statistic,
                                sign_agreement=np.mean(np.sign(beta_a)==np.sign(beta_b)),
                                median_abs_beta_change=np.median(abs(beta_a-beta_b)),
                                median_se_ratio=np.median(a["stderr"][i]/b["stderr"][j]),
                                descriptive_bh_jaccard=(sig_a&sig_b).sum()/max((sig_a|sig_b).sum(),1)))
    pd.DataFrame(results).to_csv(args.output/"effect_stability.tsv",sep="\t",index=False)


if __name__=="__main__":
    main()
