"""Compare PC and LFMM2 K using shared Gram eigenspaces and group-level spatial simulations."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.linalg import cholesky, eigh, qr
from scipy.stats import chi2, false_discovery_control, t

REGULARIZATION = 1e-5
KS = (1, 2, 3, 5, 8, 10, 15, 20)


def zscore(y):
    return (y - y.mean(axis=0)) / np.maximum(y.std(axis=0, ddof=1), 1e-15)


def gram_latent(gram, design, kmax):
    left, values, _ = np.linalg.svd(zscore(design), full_matrices=False)
    weight = np.sqrt(REGULARIZATION / (REGULARIZATION + values**2))
    change = left * (weight - 1)
    projected = change @ (left.T @ gram)
    correction = (projected @ left) @ change.T
    transformed = gram + projected + projected.T + correction
    n = len(gram)
    eig, v = eigh((transformed + transformed.T) / 2, subset_by_index=(n-kmax-1, n-1))
    eig, v = eig[::-1], v[:,::-1]
    tol = n * np.finfo(float).eps * eig[0]
    u = v + (left * (1 / weight - 1)) @ (left.T @ v)
    return u * np.sqrt(np.maximum(eig, 0)), eig, tol


def ols(y, x, n_test):
    x = np.column_stack((np.ones(len(y)), zscore(x)))
    q, r = qr(x, mode="economic")
    if np.linalg.matrix_rank(r) != len(r):
        raise ValueError("Singular test design")
    projection = q.T @ y
    beta = np.linalg.solve(r, projection)[1:1+n_test]
    inv = np.linalg.solve(r, np.eye(len(r)))
    diag = np.sum(inv**2, axis=1)[1:1+n_test]
    df = len(y) - len(r)
    rss = np.maximum(np.sum(y**2, axis=0) - np.sum(projection**2, axis=0), 0)
    good = rss > 1e-12 * np.sum(y**2, axis=0)
    stderr = np.sqrt(diag[:,None] * rss / df)
    stat = np.divide(beta, stderr, where=good, out=np.full_like(beta, np.nan))
    p = 2*t.sf(abs(stat), df)
    return beta, stat, p, df, np.linalg.cond(r), q, stderr


def distances(groups):
    coords = np.deg2rad(groups[["lon","lat"]].to_numpy())
    lon, lat = coords.T
    hav = np.sin((lat[:, None]-lat)/2)**2
    hav += np.cos(lat)[:,None]*np.cos(lat) * np.sin((lon[:,None]-lon)/2)**2
    return 6371 * 2 * np.arcsin(np.sqrt(np.clip(hav, 0, 1)))


def group_aggregation(individual, group):
    levels = group.index.to_numpy()
    membership = (individual["group"].to_numpy() == levels[:, None]).astype(float)
    count = membership.sum(axis=1)
    if min(count) < 1 or not np.all(membership.sum(axis=0) == 1):
        raise ValueError("Group mapping does not cover every frozen sample exactly once")
    return membership / count[:,None], membership.T


def spatial_residual(resid, distance):
    neighbors = np.argsort(distance, axis=1)[:,1:5]
    weight = np.zeros_like(distance)
    weight[np.arange(len(distance))[:,None], neighbors] = 1
    weight = (weight + weight.T) * .5
    centered = resid - resid.mean(axis=0)
    isums = np.sum(centered * (weight @ centered), axis=0) / np.maximum(np.sum(centered**2,axis=0),1e-15)
    return isums * len(distance) / weight.sum()


def stratified_split(catalog, limit, seed):
    rng = np.random.default_rng(seed)
    selected = []
    for _, indices in catalog.groupby("chrom", sort=True).indices.items():
        size = max(1, int(np.ceil(limit*len(indices)/len(catalog))))
        selected.extend(rng.choice(indices,min(size,len(indices)),replace=False))
    return np.asarray(sorted(selected))


def observed(inputs, catalog, y, raw, x, group, membership, dist, count, choices, labels, out):
    records = []
    latent, eigen, tol = gram_latent(raw, x, max(choices))
    for k in choices:
        if eigen[k-1] <= tol or eigen[k-1]-eigen[k] <= tol:
            raise ValueError(f"K={k} not resolved")
        design = np.column_stack([x, latent[:,:k]])
        coeff, stats, p, df, condition, basis, stderr = ols(y, design, len(labels))
        idx = stratified_split(catalog, 2000, 25928)
        residual = y[:,idx] - basis @ (basis.T @ y[:,idx])
        moran = spatial_residual(membership @ residual,dist)
        pc_external = inputs[[f"PC{i}" for i in range(11,21)]].to_numpy()
        pc_correlation = zscore(pc_external).T @ zscore(residual) / (len(residual)-1)
        latent_corr = np.abs(zscore(inputs[[f"PC{i}" for i in range(1,11)]].to_numpy()).T
                             @ zscore(latent[:,:k]) / (len(latent)-1))
        recon = np.sum(residual**2) / np.sum(y[:,idx]**2)
        fitted = membership @ latent[:,:k]
        group_spatial_latent = spatial_residual(fitted, dist)
        for i, name in enumerate(labels):
            good = np.isfinite(stats[i])
            raw_lambda = np.median(stats[i,good]**2) / chi2.ppf(.5,1)
            gc = chi2.sf(stats[i,good]**2 / raw_lambda, 1)
            if np.any(good):
                q = false_discovery_control(gc)
                np.savez_compressed(out / f"effect_pc{count}_k{k}_{name}.npz",
                                    loci=catalog["locus"].to_numpy(dtype=str)[good], beta=coeff[i,good],
                                    stderr=stderr[i,good], p_raw=p[i,good], p_gc=gc, q=q)
            records.append(dict(pc=count,k=k,environment=name,tested=int(good.sum()),
                                residual_df=df,rank=len(design[0])+1,condition=condition,
                                raw_lambda=raw_lambda,residual_moran_median=np.median(moran),
                                residual_pc11_20_rms=np.sqrt(np.mean(pc_correlation**2)),
                                max_abs_latent_pc_corr=latent_corr.max(),
                                res_genotype_fraction=recon,latent_moran_median=np.median(group_spatial_latent),
                                spectral_eigenvalue=eigen[k-1], spectral_gap=eigen[k-1]-eigen[k]))
        print(f"Observed PC{count}, K={k}, {len(catalog)} alleles", flush=True)
    return records


def simulations(individual, group, catalog, y, dist, onehot, pcs, ks, n_rep, out, climate_covariance):
    # Same group value for each animal. Three explicit correlation scales define
    # generative diagnostics under known nulls, with zero genotype-dependent assignment.
    rng = np.random.default_rng(790112)
    fixed = individual[[f"PC{i}" for i in range(1,max(pcs)+1)] + ["lon","lat"]].to_numpy()
    subset = stratified_split(catalog, 2200, 38115)
    fit_index = subset[::2]
    test_index = subset[1::2]
    train = y[:,fit_index]
    test = y[:,test_index]
    gram = train @ train.T
    ref_sd = test.std(axis=0, ddof=1)
    records = []
    for rep in range(n_rep):
        length = (250, 750, 1500)[rep % 3]
        covariance = .85*np.exp(-dist/length) + np.eye(len(dist))*.15
        env_group = cholesky(covariance, lower=True) @ rng.standard_normal((len(group),5))
        if climate_covariance is not None:
            env_group = env_group @ climate_covariance.T
        env = onehot @ zscore(env_group)
        effect = rng.choice([-1,1],size=len(test_index)) * .15 * ref_sd
        injected = test + zscore(env[:,[0]]) * effect
        for pc in pcs:
            covs = fixed[:,list(range(pc))+[-2,-1]]
            x = np.column_stack([env,covs])
            latent, _, _ = gram_latent(gram,x,max(ks))
            for k in ks:
                design = np.column_stack([x,latent[:,:k]])
                b, s, p, df, condition, _, _ = ols(test,design,5)
                b_alt,s_alt,_,_,_,_,_ = ols(injected,design,1)
                cutoff = np.nanquantile(np.abs(s[0]),.95)
                for j in range(5):
                    shat = np.isfinite(s[j])
                    lambda_raw = np.nanmedian(s[j]**2)/chi2.ppf(.5,1)
                    calibrated = chi2.sf(s[j, shat]**2/lambda_raw,1)
                    records.append(dict(rep=rep, spatial_range_km=length,pc=pc,k=k,env_index=j+1,
                                        tested=int(shat.sum()),fpr_05=np.mean(p[j,shat]<.05),

                                        raw_lambda=lambda_raw,
                                        gc_fpr_05=np.mean(calibrated < .05),
                                        gc_fpr_01=np.mean(calibrated < .01),
                                        gc_fpr_001=np.mean(calibrated < .001),
                                        gc_fpr_0001=np.mean(calibrated < .0001),
                                        gc_any_bh=float(np.any(false_discovery_control(calibrated) < .05)),

                                        injection_beta_rmse=np.sqrt(np.mean((b_alt[0]-effect)**2)) if j==0 else np.nan,
                                        injection_matched_power=np.nanmean(np.abs(s_alt[0])>cutoff) if j==0 else np.nan,
                                        injection_direction_accuracy=np.mean(np.sign(b_alt[0])==np.sign(effect)) if j==0 else np.nan,
                                        residual_df=df,condition=condition))
        print(f"Completed spatial simulation {rep+1}/{n_rep}", flush=True)
    pd.DataFrame(records).to_csv(out,sep="\t",index=False)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs",type=Path,required=True)
    parser.add_argument("--output",type=Path,required=True)
    parser.add_argument("--pc",nargs="+",type=int,required=True)
    parser.add_argument("--k",nargs="+",type=int,default=KS)
    parser.add_argument("--reps",type=int,default=12)
    parser.add_argument("--subset",type=int)
    parser.add_argument("--match-climate-covariance",action="store_true")
    args = parser.parse_args()
    directory = args.inputs
    if not (directory/"complete.json").exists():
        raise ValueError("Prepared verified genotype and PCA diagnostics are required")
    meta = pd.read_csv(directory/"individual_design.tsv",sep="\t",index_col="id")
    groups = pd.read_csv(directory/"group_design.tsv",sep="\t",index_col="id")
    catalog = pd.read_csv(directory/"marker_catalog.tsv.gz",sep="\t")
    catalog = catalog[catalog["lfmm_eligible"]].reset_index(drop=True)
    g = np.load(directory/"dosage_complete.npy")
    if not np.array_equal(np.load(directory/"lfmm_loci.npy"),catalog["locus"].to_numpy()):
        raise ValueError("Unequal genotype matrix marker order")
    if args.subset:
        indices = stratified_split(catalog,args.subset,197700)
        g, catalog = g[:,indices], catalog.iloc[indices].reset_index(drop=True)
    y = g.astype(np.float64)
    y -= y.mean(axis=0)
    gram = y @ y.T
    settings = json.loads((directory/"complete.json").read_text())
    dist = distances(groups)
    mean, onehot = group_aggregation(meta,groups)
    labels = settings["environments"]
    output = args.output
    output.mkdir(parents=True,exist_ok=True)
    rows = []
    for pc in args.pc:
        names = labels + [f"PC{i}" for i in range(1,pc+1)] + settings["geography"]
        rows.extend(observed(meta,catalog,y,gram,meta[names].to_numpy(),groups,mean,
                             dist,pc,args.k,labels,output))
    pd.DataFrame(rows).to_csv(output/"observed.tsv",sep="\t",index=False)
    if args.reps:
        climate_factor = cholesky(np.corrcoef(groups[labels].to_numpy().T),lower=True) if args.match_climate_covariance else None
        simulations(meta,groups,catalog,y,dist,onehot,args.pc,args.k,args.reps,
                    output/"spatial_simulations.tsv",climate_factor)
    (output/"complete.json").write_text(json.dumps(dict(pc=args.pc,k=args.k,markers=len(catalog),
                                         n_reps=args.reps,regularization=REGULARIZATION,
                                         matched_climate_covariance=args.match_climate_covariance),indent=2)+"\n")


if __name__ == "__main__":
    main()
