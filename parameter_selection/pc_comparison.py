"""Compare group-level partial rank and partial RDA under fixed genome-wide PCs."""
import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.linalg import cholesky, qr
from scipy.stats import chi2, rankdata, t

from lfmm_diagnostics import distances, spatial_residual, zscore

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
from partial_rank import partial_rank


def basis(values):
    q, r = qr(np.column_stack([np.ones(len(values)), zscore(values)]), mode="economic")
    if np.linalg.matrix_rank(r) < r.shape[0]:
        raise ValueError("Rank-deficient group-level design")
    return q


def residualize(y, q):
    return y - q @ (q.T @ y)


def diagnose_pc(groups, adjusted, env, y_rda, rank_y, plots, pc, n_reps):
    dist = distances(groups)
    fixed = groups[[f"PC{i}" for i in range(1,pc+1)] + adjusted].to_numpy()
    q_fixed = basis(fixed)
    y_res = residualize(y_rda,q_fixed)
    x = groups[env].to_numpy()
    x_res = residualize(x,q_fixed)
    x_q, _ = qr(x_res,mode="economic")
    fitted = x_q.T @ y_res
    inertia = (fitted*fitted).sum() / np.sum(y_rda**2)
    total = np.sum(y_res**2)
    partial_fraction = (fitted*fitted).sum()/total
    n = len(groups)
    df_rda = n - q_fixed.shape[1] - len(env)
    res = residualize(y_rda,basis(np.column_stack((fixed,x))))
    moran = spatial_residual(res,dist)
    keep = groups[[f"PC{i}" for i in range(11,21)]].to_numpy()
    split_r2 = []
    for marker_fold in (np.arange(y_rda.shape[1]) % 2 == 0, np.arange(y_rda.shape[1]) % 2 == 1):
        scores = zscore(res[:,marker_fold])
        split_r2.append(float(np.mean((zscore(keep).T @ scores / (len(res)-1))**2)))
    partial_rho, p, n_group, detail = partial_rank(rank_y, x, fixed, min_groups=8, return_diagnostics=True)
    observed_rows = []
    for i, name in enumerate(env):
        finite = np.isfinite(p[:,i])
        v = chi2.isf(p[finite,i],1)
        observed_rows.append(dict(pc=pc,method="partial_rank",environment=name,n_tested=int(finite.sum()),
                                  raw_lambda=np.median(v)/chi2.ppf(.5,1),
                                  median_df=np.median(detail["df"][finite]),
                                  group_n_min=np.min(n_group[finite])))
    observed_rows.append(dict(pc=pc,method="partial_RDA",environment="joint",n_tested=y_rda.shape[1],
                              raw_lambda=np.nan,median_df=df_rda,group_n_min=n))

    # Held-out spatial blocks, keeping each environment group intact.
    blocks = groups["block"].to_numpy()
    block_labels = np.unique(blocks)
    folds = np.random.default_rng(127012).permutation(block_labels)
    pred = np.empty_like(y_rda)
    baseline = np.empty_like(y_rda)
    full = np.column_stack([np.ones(n),zscore(fixed),zscore(x)])
    for fold in np.array_split(folds, 5):
        test = np.isin(blocks,fold)
        train = ~test
        b = np.linalg.lstsq(full[train],y_rda[train],rcond=None)[0]
        pred[test] = full[test] @ b
        reduced = full[:,:q_fixed.shape[1]]
        baseline[test] = reduced[test] @ np.linalg.lstsq(reduced[train],y_rda[train],rcond=None)[0]
    rda = dict(pc=pc,groups=n,residual_df=df_rda,markers=y_rda.shape[1],constrained_fraction=inertia,
               partial_constrained_fraction=partial_fraction,
               residual_moran_median=np.median(moran), residual_pc11_20_r2=np.mean(split_r2),
               heldout_rda_mse=np.mean((y_rda-pred)**2),
               heldout_reduced_mse=np.mean((y_rda-baseline)**2))
    rda_sim = []
    rng = np.random.default_rng(91220)
    rank_res = residualize(rankdata(y_rda,axis=0),q_fixed)
    rank_norm = np.linalg.norm(rank_res,axis=0)
    for rep in range(n_reps):
        scale = (250,750,1500)[rep%3]
        kernel = .85*np.exp(-dist/scale) + np.eye(n)*.15
        simulated = cholesky(kernel,lower=True) @ rng.standard_normal((n,len(env)))
        rb = q_fixed
        sr = residualize(rankdata(simulated,axis=0),rb)
        norm = np.linalg.norm(sr,axis=0)
        rho = ((sr.T @ rank_res) / (norm[:,None] * rank_norm[None,:])).clip(-1,1)
        df = n - q_fixed.shape[1] - 1
        test = abs(rho) * np.sqrt(df/np.maximum(1-rho**2,1e-12))
        raw = 2*t.sf(test,df)
        rda_sim.append(dict(pc=pc,rep=rep,range_km=scale,rank_nominal_fpr=np.mean(raw<.05)))
    pd.DataFrame(rda_sim).to_csv(plots/f"pc{pc}_group_simulations.tsv",sep="\t",index=False)
    return observed_rows,rda,partial_rho


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs",type=Path,required=True)
    parser.add_argument("--output",type=Path,required=True)
    args = parser.parse_args()
    complete = json.loads((args.inputs/"complete.json").read_text())
    groups = pd.read_csv(args.inputs/"group_design.tsv",sep="\t",index_col="id")
    catalog = pd.read_csv(args.inputs/"marker_catalog.tsv.gz",sep="\t")
    frequencies = np.load(args.inputs/"group_frequency_all.npy")
    keep = catalog["rda_eligible"].to_numpy()
    y = zscore(frequencies[:,keep])
    rank_y = frequencies
    out = args.output
    out.mkdir(parents=True,exist_ok=True)
    rows, rda, rank = [],[],[]
    for pc in (5,10):
        observed, group_rda, partial_rho = diagnose_pc(groups,complete["geography"],complete["environments"],
                                                       y,rank_y,out,pc,30)
        rows.extend(observed)
        rda.append(group_rda)
        rank.append(partial_rho)
        print(f"Group diagnostics PC{pc}: {group_rda}",flush=True)
    d = []
    for i,name in enumerate(complete["environments"]):
        finite = np.isfinite(rank[0][:,i]) & np.isfinite(rank[1][:,i])
        a,b = rank[0][finite,i],rank[1][finite,i]
        r = np.corrcoef(rankdata(a),rankdata(b))[0,1]
        d.append(dict(environment=name,common_loci=len(a),spearman_effect=r,
                      sign_agreement=np.mean(np.sign(a)==np.sign(b)),median_absolute_change=np.median(abs(a-b))))
    for name,data in [("group_observed",rows),("partial_rda",rda),("partial_rank_stability",d)]:
        pd.DataFrame(data).to_csv(out/f"{name}.tsv",sep="\t",index=False)
    (out/"complete.json").write_text(json.dumps({"group_n":len(groups),"rda_markers":int(keep.sum()),
                                                 "spatial_blocks":groups.block.nunique()},indent=2)+"\n")


if __name__ == "__main__":
    main()
