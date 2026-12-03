"""Paired spatial benchmarks using frozen dosages and simulated climate and effects."""
import argparse
import hashlib
import os
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.linalg import cholesky
from scipy.stats import false_discovery_control

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"parameter_selection"))
from lfmm_diagnostics import distances, gram_latent, group_aggregation, stratified_split, zscore
from methods import conditional_score, design_matrix, gls_test, lfmm_tests

RANGES = (250, 750, 1500)
ALPHAS = (.05,.01,.001,.0001,.05/50472)
STATE = {}


def setup(path, size, pc, k, seed, panel_mode, group_cap):
    meta = pd.read_csv(path/"individual_design.tsv",sep="\t",index_col="id")
    groups = pd.read_csv(path/"group_design.tsv",sep="\t",index_col="id")
    catalog = pd.read_csv(path/"marker_catalog.tsv.gz",sep="\t").query("lfmm_eligible").reset_index(drop=True)
    expected = np.load(path/"lfmm_loci.npy")
    if not np.array_equal(expected,catalog.locus.to_numpy()):
        raise ValueError("ALT ordering differs")
    g = np.load(path/"dosage_complete.npy",mmap_mode="r")
    if g.shape != (len(meta),len(catalog)):
        raise ValueError("Genotype shape differs from design")
    if group_cap:
        rng = np.random.default_rng(915620)
        positions = [rng.choice(list(v), min(len(v),group_cap),replace=False)
                     for v in meta.groupby("group").indices.values()]
        keep = np.sort(np.concatenate(positions))
        meta = meta.iloc[keep]
        g = g[keep]
    # Alternate whole chromosome folds keep physically linked nearby loci out
    # of the factor-training set. Genome-size diagnostics also test the full
    # scanned family with in-sample factors as used in the legacy workflow.
    training = catalog.chrom.astype(str).isin([str(i) for i in range(1,40,2)]).to_numpy(copy=True)
    if panel_mode == "cross_chromosome":
        available = np.flatnonzero(~training)
    else:
        available = np.arange(len(catalog))
        training[:] = True
    positions = (available if size == 0 else available[stratified_split(
        catalog.iloc[available].reset_index(drop=True),size,seed)])
    bank = np.flatnonzero(training)
    if panel_mode == "cross_chromosome":
        bank = bank[stratified_split(catalog.iloc[bank].reset_index(drop=True),7000,7294)]
    train = g[:,bank].astype(float)
    train -= train.mean(axis=0)
    gram = train@train.T
    labels = [f"PC{i}" for i in range(1,pc+1)]+["lon","lat"]
    avg, onehot = group_aggregation(meta,groups)
    group_ids = onehot.argmax(axis=1)
    dist = distances(groups)
    counts = onehot.sum(axis=0)
    test = g[:,positions].astype(float)
    af = test.mean(axis=0)/2
    maf = np.minimum(af,1-af)
    maf_bin = np.digitize(maf,[.025,.10,.25])
    sd = test.std(axis=0,ddof=1)
    test -= test.mean(axis=0)
    xcov = meta[labels].to_numpy()
    group_y = avg@test
    group_x = avg@xcov
    # Group sampling variance proxy f(1-f)/(2n), in centered diploid dosage
    # units multiplied by four. Reference geometries are fixed for all replicates.
    kernel = np.exp(-dist/750)
    covariances = [.65*kernel+.35*np.eye(len(dist))+np.diag(18/counts)
                   for _ in range(4)]
    gls_cov = []
    for cov, frequency in zip(covariances,(.0125,.0625,.175,.375)):
        # Additional variance floor allows pooled population overdispersion.
        gls_cov.append((2*frequency*(1-frequency))*cov + .025*np.eye(len(counts)))
    names = ["bio3","bio15","bio18","wind","srad"]
    climate = cholesky(np.corrcoef(groups[names].to_numpy().T),lower=True)
    structures = group_x[:,:min(pc,3)]
    kernels = {"LFMM2_CR2":np.eye(len(dist))}
    for bandwidth in (500,1500):
        kernels[f"LFMM2_spatial_{bandwidth}"] = .95*np.exp(-dist/bandwidth)+.05*np.eye(len(dist))
    mask_summary = dict(n_individuals=len(meta),n_groups=len(groups),smallest_group=int(min(counts)),
                        largest_group=int(max(counts)),tested_alts=len(positions),training_alts=len(bank),
                        phase=panel_mode,pc=pc,k=k,marker_seed=seed)
    return dict(test=test,gram=gram,xcov=xcov,group_x=group_x,avg=avg,onehot=onehot,
                group_ids=group_ids,dist=dist,sd=sd,maf_bin=maf_bin,climate=climate,structure=structures,

                group_y=group_y,kernels=kernels,gls_cov=gls_cov,k=k,summary=mask_summary,
                inplace_factors=panel_mode=="in_sample")


def summary(name, result, effect, case, info, maf_bin):
    p,b,half,df = result
    for j in range(5):
        valid = np.isfinite(p[j])
        signal = effect[j] != 0
        null = ~signal
        sig = np.zeros(len(signal),dtype=bool)
        sig[valid] = false_discovery_control(p[j,valid]) < .05
        d = dict(**info,case=case,method=name,environment=j+1,tested=int(valid.sum()),
                 n_null=int((valid&null).sum()),n_signal=int(signal.sum()),discoveries=int(sig.sum()),
                 false_discoveries=int((sig&null).sum()),any_discovery=int(sig.any()),
                 true_discoveries=int((sig&signal).sum()),mean_df=float(np.median(df)))
        for i,a in enumerate(ALPHAS):
            d[f"null_hits_{i}"] = int((valid&null&(p[j]<a)).sum())
        ci = valid & np.isfinite(half[j])
        covered = np.abs(b[j]-effect[j]) <= half[j]
        d.update(null_ci_n=int((ci&null).sum()),null_covered=int((ci&null&covered).sum()),
                 signal_ci_n=int((ci&signal).sum()),signal_covered=int((ci&signal&covered).sum()),
                 squared_effect_error=np.sum((b[j,signal]-effect[j,signal])**2),
                 sign_correct=int((np.sign(b[j,signal])==np.sign(effect[j,signal])).sum()))
        for i in range(4):
            local = maf_bin == i
            d[f"maf{i}_null"] = int((local&null&valid).sum())
            d[f"maf{i}_hits"] = int((local&null&valid&(p[j]<.05)).sum())
        yield d


def worker(item):
    rep, seed, dest = item
    out = dest/f"rep_{rep:05d}.tsv"
    if out.exists():
        return
    s = STATE
    rng = np.random.default_rng(np.random.SeedSequence([seed,rep]))
    length = RANGES[rep%3]
    correlated = (rep//3)%2 == 1
    structured = (rep//6)%2 == 1
    kernel = .85*np.exp(-s["dist"]/length)+.15*np.eye(len(s["dist"]))
    env = cholesky(kernel,lower=True)@rng.standard_normal((len(kernel),5))
    if correlated:
        env = env@s["climate"].T
    if structured:
        env += .65*zscore(s["structure"])@rng.normal(size=(s["structure"].shape[1],5))
    exposure = zscore(s["onehot"]@env)
    group_exposure = s["avg"]@exposure
    x = np.column_stack((exposure,s["xcov"]))
    latent, eig, tol = gram_latent(s["gram"],x,s["k"])
    if eig[s["k"]-1] <= tol:
        raise ValueError("Latent design is numerically unresolved")
    design = design_matrix(np.column_stack((x,latent[:,:s["k"]])))
    # Fixed genotype-only latent factors for the conditional climate score.
    # Explicit climate is omitted entirely from this nuisance training step.
    fixed_latent = s["fixed_latent"]
    group_cov = np.column_stack((s["group_x"],s["avg"]@fixed_latent))
    test = s["test"]
    effects = np.zeros((5,test.shape[1]))
    n_signal = max(10,int(.03*test.shape[1]))
    clustered = bool((rep//12)%2)
    if clustered:
        # Contiguous runs in the ordered chromosome-by-position ALT index.
        centers = rng.choice(np.arange(5,test.shape[1]-6),max(1,n_signal//6),replace=False)
        ix = np.unique((centers[:,None]+np.arange(-3,4)).ravel())[:n_signal]
    else:
        ix = rng.choice(test.shape[1],n_signal,replace=False)
    env_index = rng.integers(0,5,len(ix))
    effects[env_index,ix] = s["sd"][ix]*rng.choice([-.30,-.15,.15,.30],len(ix))
    info = dict(rep=rep,length=length,climate_correlated=correlated,pc_aligned=structured,clustered_signal=clustered)
    rows = []
    for case in ("global_null","mixed"):
        effect = effects if case=="mixed" else np.zeros_like(effects)
        y = test+exposure@effect if case=="mixed" else test
        gy = s["group_y"]+group_exposure@effect if case=="mixed" else s["group_y"]
        current, current_group = design, group_cov
        if case == "mixed" and s["inplace_factors"]:
            # Exact low-rank update for factors fitted on the simulated scan.
            coefficient = effects[:,ix]
            interaction = (test[:,ix]@coefficient.T)@exposure.T
            mixed_gram = s["gram"] + interaction + interaction.T + (
                exposure@(coefficient@coefficient.T))@exposure.T
            new_latent,_,_ = gram_latent(mixed_gram,x,s["k"])
            current = design_matrix(np.column_stack((x,new_latent[:,:s["k"]])))
            climate_free,_,_ = gram_latent(mixed_gram,s["xcov"],s["k"])
            current_group = np.column_stack((s["group_x"],s["avg"]@climate_free[:,:s["k"]]))
        methods = list(lfmm_tests(current,y,s["group_ids"],s["kernels"]))
        methods.extend((
            ("group_spatial_GLS",gls_test(group_exposure,current_group,gy,s["gls_cov"],s["maf_bin"])),
            ("group_spatial_null_750",conditional_score(group_exposure,current_group,gy,
                                      .85*np.exp(-s["dist"]/750)+.15*np.eye(len(kernel)))),
            ("group_spatial_null_oracle",conditional_score(group_exposure,current_group,gy,kernel)),
        ))
        for name,result in methods:
            rows.extend(summary(name,result,effect,case,info,s["maf_bin"]))
    temp = out.with_suffix(".partial")
    pd.DataFrame(rows).to_csv(temp,sep="\t",index=False)
    temp.replace(out)
    print(f"completed replicate {rep}",flush=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs",type=Path,required=True)
    parser.add_argument("--output",type=Path,required=True)
    parser.add_argument("--size",type=int,required=True,help="0 selects all available markers")
    parser.add_argument("--reps",type=int,required=True)
    parser.add_argument("--seed",type=int,required=True)
    parser.add_argument("--marker-seed",type=int,default=19365)
    parser.add_argument("--workers",type=int,default=8)
    parser.add_argument("--pc",type=int,default=5)
    parser.add_argument("--k",type=int,default=20)
    parser.add_argument("--group-cap",type=int,default=0)
    parser.add_argument("--mode",choices=("cross_chromosome","in_sample"),default="cross_chromosome")
    args=parser.parse_args()
    args.output.mkdir(parents=True,exist_ok=True)
    settings = {k:str(v) if isinstance(v,Path) else v for k,v in vars(args).items() if k!="workers"}
    settings["source_sha256"] = hashlib.sha256(Path(__file__).read_bytes()+
                                                Path(__file__).with_name("methods.py").read_bytes()).hexdigest()
    receipt = args.output/"settings.json"
    if receipt.exists() and json.loads(receipt.read_text()) != settings:
        raise ValueError("Run settings or code changed. Use a new output directory.")
    temporary = receipt.with_suffix(".partial")
    temporary.write_text(json.dumps(settings,indent=2)+"\n")
    os.replace(temporary,receipt)
    STATE.update(setup(args.inputs,args.size,args.pc,args.k,args.marker_seed,args.mode,args.group_cap))
    STATE["fixed_latent"],_,_=gram_latent(STATE["gram"],STATE["xcov"],args.k)
    (args.output/"denominators.json").write_text(json.dumps(STATE["summary"],indent=2)+"\n")
    import multiprocessing
    with ProcessPoolExecutor(max_workers=args.workers,mp_context=multiprocessing.get_context("fork")) as pool:
        list(pool.map(worker,[(i,args.seed,args.output) for i in range(args.reps)]))
    frames = [pd.read_csv(args.output/f"rep_{i:05d}.tsv",sep="\t") for i in range(args.reps)]
    result = args.output/"results.partial"
    pd.concat(frames,ignore_index=True).to_csv(result,sep="\t",index=False)
    result.replace(args.output/"results.tsv")


if __name__=="__main__":
    main()
