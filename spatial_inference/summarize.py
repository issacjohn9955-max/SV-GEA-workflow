"""Summarize paired error rates and uncertainty at the replicate level."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import t

from study import ALPHAS


def bounds(values):
    a = np.asarray(values,dtype=float)
    a = a[np.isfinite(a)]
    if len(a)<2:
        return np.nan,np.nan,np.nan
    mean = a.mean()
    delta = t.ppf(.975,len(a)-1)*a.std(ddof=1)/np.sqrt(len(a))
    return mean, max(0,mean-delta), mean+delta


def summarize(raw):
    raw = raw.copy()
    for i,_ in enumerate(ALPHAS):
        raw[f"fpr_{i}"] = raw[f"null_hits_{i}"]/raw.n_null
    raw["fdp"] = raw.false_discoveries/raw.discoveries.clip(lower=1)
    raw["null_coverage"] = raw.null_covered/raw.null_ci_n
    raw["signal_coverage"] = raw.signal_covered/raw.signal_ci_n
    raw["bh_power"] = raw.true_discoveries/raw.n_signal.replace(0,np.nan)
    raw["effect_rmse"] = np.sqrt(raw.squared_effect_error/raw.n_signal.replace(0,np.nan))
    raw["sign_accuracy"] = raw.sign_correct/raw.n_signal.replace(0,np.nan)
    key = ["phase","method","case","rep","length","climate_correlated","pc_aligned","clustered_signal"]
    measures = [f"fpr_{i}" for i in range(len(ALPHAS))]+[
        "fdp","bh_power","null_coverage","signal_coverage","effect_rmse","sign_accuracy","mean_df"
    ]
    # The five outcomes share climates, genotype, and spatial geometry. Average
    # within replicate before estimating Monte Carlo variability.
    rep = raw.groupby(key,dropna=False)[measures].mean().reset_index()
    for group in (["phase","method","case"],["phase","method","case","length"],
                  ["phase","method","case","climate_correlated","pc_aligned"],
                  ["phase","method","case","clustered_signal"]):
        rows = []
        for k, r in rep.groupby(group,dropna=False):
            row = dict(zip(group,k))
            row["reps"] = len(r)
            for metric in measures:
                m,lo,hi = bounds(r[metric])
                if m==0 and metric in ("fdp","fpr_0"):
                    hi = 1-.05**(1/len(r))
                row.update({metric:m,f"{metric}_lo":lo,f"{metric}_hi":hi})
            rows.append(row)
        yield group, pd.DataFrame(rows)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--runs",nargs="+",required=True,type=Path)
    parser.add_argument("--output",required=True,type=Path)
    args=parser.parse_args()
    frames=[]
    for run in args.runs:
        d=pd.read_csv(run/"results.tsv",sep="\t")
        d["phase"]=run.name
        frames.append(d)
    args.output.mkdir(parents=True,exist_ok=True)
    all_rows = pd.concat(frames,ignore_index=True)
    for label,(_, report) in zip(("method_summary","by_scale","by_climate_and_structure","by_signal_layout"),
                                summarize(all_rows)):
        report.to_csv(args.output/f"{label}.tsv",sep="\t",index=False)
    maf_rows = []
    for (phase,case,method),f in all_rows.groupby(["phase","case","method"]):
        for bin_ in range(4):
            n = f[f"maf{bin_}_null"].sum()
            maf_rows.append(dict(phase=phase,case=case,method=method,maf_bin=bin_,
                                 tested_cells=n,nominal_05_rate=f[f"maf{bin_}_hits"].sum()/max(1,n)))
    pd.DataFrame(maf_rows).to_csv(args.output/"by_maf.tsv",sep="\t",index=False)


if __name__=="__main__":
    main()
