"""Screen group covariance, PC/K and missingness using separate seeded simulations."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import hashlib
import json
import multiprocessing
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.linalg import cholesky
from scipy.special import expit
from scipy.stats import false_discovery_control

ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/"parameter_selection"),str(ROOT/"spatial_inference"),str(ROOT/"locus_inference")]
from scan import ENV, structural_grams
from lfmm_diagnostics import distances, gram_latent, zscore
from methods import fit, gls_test

STATE={}
TARGET=("1","5","10","22")
EFFECTS=(.2,.4,.8,1.2)


def metrics(p,b,half,truth,amplitudes):
    active=truth!=0
    rejection=false_discovery_control(p,axis=1)<=.05
    nreject=rejection.sum(axis=1)
    return dict(any_rejection=float(rejection.any()),
                mean_environment_fdp=float(((rejection&~active).sum(axis=1)/np.maximum(nreject,1)).mean()),
                nominal=float((p[~active]<.05).mean()),
                tail=float((p[~active]<.001).mean()),
                family_tail=float((p[~active]<.05/p.shape[1]).mean()),
                coverage=float((abs(b-truth)<=half).mean()),
                active_coverage=float((abs(b[active]-truth[active])<=half[active]).mean()) if active.any() else np.nan,
                directional_bias=float(((b[active]-truth[active])*np.sign(truth[active])).mean()) if active.any() else np.nan,
                **{f"power_{a}":float(rejection[amplitudes==a].mean()) if (amplitudes==a).any() else np.nan
                   for a in EFFECTS})


def replicate(task):
    rep,seed,out,variant=task
    target=out/f"rep_{rep:04d}.tsv"
    if target.exists():
        return
    s=STATE
    rng=np.random.default_rng([seed,rep])
    e=s["env"]
    if rep%2:
        x=s["random_root"]@rng.normal(size=e.shape)@s["environment_root"].T
        e=zscore(x)
    fixed=s["fixed"]
    # Nonseparable stress across repetitions with observed cross-locus residual LD.
    root=s["truth_roots"][rep%len(s["truth_roots"])]
    error=root@rng.normal(size=(len(e),len(e)-1))@s["ld"]/np.sqrt(len(e)-1)
    sig=rng.choice(error.shape[1],int(.08*error.shape[1]),replace=False)
    signal=np.zeros((e.shape[1],error.shape[1]))
    amp=np.zeros_like(signal)
    for idx,cols in enumerate(np.array_split(sig,len(EFFECTS))):
        j=rng.integers(0,e.shape[1],size=len(cols))
        a=EFFECTS[idx]
        amp[j,cols]=a
        signal[j,cols]=a*np.std(error[:,cols],axis=0,ddof=1)*rng.choice([-1,1],len(cols))
    info=dict(rep=rep,climate="spatial_random" if rep%2 else "observed",range_km=(250,750,1500)[rep%3])
    results=[]
    for case in ("global_null","mixed"):
        truth=np.zeros_like(signal) if case=="global_null" else signal
        y=s["baseline"]+error+e@truth
        amplitudes=np.zeros_like(amp) if case=="global_null" else amp
        for name,nuisance,cov in s["models"]:
            p,b,half,df=gls_test(e,nuisance,y,[cov],s["bin"])
            results.append(dict(**info,case=case,mechanism="complete",method=name,df=df,
                                **metrics(p,b,half,truth,amplitudes)))
        # Continuous within-group perturbation tests selection mechanisms with no
        # hard calls. The group-average full response equals the simulated target.
        noise=rng.normal(size=(len(s["idx"]),y.shape[1]))*.45
        noise-= (s["avg"]@noise)[s["idx"]]
        yi=y[s["idx"]]+noise
        x=e[s["idx"],0]
        features=zscore(np.column_stack((x,s["pc1"],s["quality"])))
        features=np.column_stack((np.ones(len(x)),features))
        for mechanism in ("MCAR","MAR","MNAR"):
            lin=np.zeros((len(x),1))+.95
            if mechanism!="MCAR":
                lin=lin+(.35*features[:,1]+.50*features[:,2]+.65*features[:,3])[:,None]
            if mechanism=="MNAR":
                lin=lin+1.35*features[:,1,None]*noise
            prob=np.clip(expit(lin),.08,.98)
            observed=(rng.random(yi.shape)<prob)
            enough=(s["indicator"].T@observed)>=1
            keep=enough.all(axis=0)
            if not keep.any():
                raise ValueError("No common simulated locus covers the retained environmental groups")
            obs=observed[:,keep]
            local=yi[:,keep]
            # Test groups are never used when estimating their call probabilities.
            pred=np.ones(len(x))
            for fold in np.unique(s["fold"]):
                train=s["fold"]!=fold
                pred[~train]=np.clip(expit(features[~train]@pooled_coefficients(features[train],observed[train])),.05,1)
            for method,weight in (("GLS_complete_case",obs.astype(float)),
                                  ("GLS_IPW_crossfit",obs/pred[:,None]),
                                  ("GLS_IPW_oracle",obs/np.broadcast_to(prob,observed.shape)[:,keep])):
                den=s["indicator"].T@weight
                observed_y=(s["indicator"].T@(weight*local))/den
                p,b,half,df=gls_test(e,fixed,observed_y,[s["baseline_cov"]],np.zeros(keep.sum(),int))
                # Untestable simulated members remain in this prespecified family with p=1.
                p_full=np.ones(truth.shape); b_full=np.full(truth.shape,np.nan); h_full=b_full.copy()
                p_full[:,keep],b_full[:,keep],h_full[:,keep]=p,b,half
                row=metrics(p_full,b_full,h_full,truth,amplitudes)
                active=truth[:,keep]!=0
                row["coverage"]=float((abs(b-truth[:,keep])<=half).mean())
                if active.any():
                    row["active_coverage"]=float((abs(b[active]-truth[:,keep][active])<=half[active]).mean())
                    row["directional_bias"]=float(((b[active]-truth[:,keep][active])*np.sign(truth[:,keep][active])).mean())
                ess=weight.sum(axis=0)**2/(weight**2).sum(axis=0)
                results.append(dict(**info,case=case,mechanism=mechanism,method=method,df=df,
                                    n_loci=int(keep.sum()),brier=float(np.mean((observed-pred[:,None])**2)),
                                    weight_max=float(weight.max()),ess_median=float(np.median(ess)),**row))
    temporary=target.with_suffix(".partial")
    pd.DataFrame(results).to_csv(temporary,sep="\t",index=False)
    temporary.replace(target)
    print(f"completed replicate {rep} [{variant}]",flush=True)


def pooled_coefficients(features, observed):
    """Return coefficients for shared out-of-block propensity fitting."""
    response=observed.mean(axis=1)
    beta=np.zeros(features.shape[1])
    penalty=np.diag([0]+[.5]*(features.shape[1]-1))
    for _ in range(12):
        p=np.clip(expit(features@beta),.001,.999)
        step=np.linalg.solve((features.T*(p*(1-p)))@features+penalty,
                             features.T@(response-p)-penalty@beta)
        beta+=step
        if np.max(abs(step))<1e-8:
            break
    return beta


def setup(args):
    meta=pd.read_csv(args.design/"individual_design.tsv",sep="\t")
    groups=pd.read_csv(args.design/"group_design.tsv",sep="\t")
    audit=pd.read_csv(args.calls/"allele_audit.tsv.gz",sep="\t",dtype={"chrom":str})
    order=pd.read_csv(args.calls/"missingness_by_sample.tsv",sep="\t",dtype=str)
    if not np.array_equal(meta.id,order["sample"]):
        raise ValueError("Sample order mismatch")
    dose=np.load(args.calls/"dosage.npy",mmap_mode="r")
    markers=pd.read_csv(args.markers,sep="\t")
    gram,grams,sizes=structural_grams(dose,audit,markers.marker)
    nuisance_gram=gram-sum(grams[c] for c in TARGET)
    select=meta.group.isin(groups.id).to_numpy()
    idx=pd.Categorical(meta.loc[select,"group"],categories=groups.id).codes
    indicator=np.eye(len(groups))[idx]
    counts=indicator.sum(axis=0)
    avg=indicator.T/counts[:,None]
    rng=np.random.default_rng(args.marker_seed)
    good=audit.legacy_status.eq("included")&audit.mac.ge(20)&~audit.locus.isin(markers.marker)
    all_rows=[]
    for chrom in TARGET:
        eligible=np.flatnonzero((good&audit.chrom.eq(chrom)).to_numpy())
        take=min(len(eligible)//2,args.per_chrom)
        if take<10:
            raise ValueError(f"Insufficient independent simulated ALT on chromosome {chrom}: {take}")
        all_rows.append(rng.choice(eligible[args.marker_seed%2::2],take,replace=False))
    rows=np.concatenate(all_rows)
    e=zscore(groups[ENV].to_numpy())
    dist=distances(groups)
    pc=meta[[f"PC{i}" for i in range(1,11)]].to_numpy()
    geo=meta[["lon","lat"]].to_numpy()
    bases={}
    for npc in (5,10):
        base=zscore(np.column_stack((pc[:,:npc],geo)))
        structure=np.column_stack((zscore(meta[ENV].to_numpy()),base))
        # Every K must use exactly its own original Gram solver factorization.
        for k in (0,8,18,20,22):
            latent=gram_latent(nuisance_gram,structure,k)[0][:,:k] if k else np.empty((len(meta),0))
            bases[npc,k]=avg@np.column_stack((base,latent))[select]
    g=avg@nuisance_gram[np.ix_(select,select)]@avg.T
    g=g/np.sqrt(np.outer(g.diagonal(),g.diagonal()))
    eye=np.eye(len(groups))
    sampling=np.diag(18/counts)
    exp={r:np.exp(-dist/r) for r in (250,750,1500)}
    baseline=.65*exp[750]+.35*eye+sampling
    d=dist*np.sqrt(3)/750
    models=[(f"PC{p}_K{k}",cov,baseline) for (p,k),cov in bases.items()]
    fixed=bases[5,20]
    models.extend((name,fixed,cov) for name,cov in (
        ("exp250",.65*exp[250]+.35*eye+sampling),
        ("exp1500",.65*exp[1500]+.35*eye+sampling),
        ("matern32",.65*(1+d)*np.exp(-d)+.35*eye+sampling),
        ("genetic",.65*g+.35*eye+sampling),
        ("joint",.40*exp[750]+.25*g+.35*eye+sampling)))
    full=avg@dose[rows][:,select].T
    design=np.column_stack((np.ones(len(groups)),zscore(bases[10,0])))
    _,b,_,ld=fit(design,full)
    scale=np.maximum(np.sqrt(np.mean(ld**2,axis=0)),.02)
    ld=ld[:-1]/np.maximum(np.sqrt(np.mean(ld[:-1]**2,axis=0)),1e-8)*scale
    return dict(env=e,idx=idx,indicator=indicator,avg=avg,pc1=pc[select,0],
                quality=1-order.loc[select,"missing_rate"].to_numpy(dtype=float),
                fold=pd.factorize(meta.loc[select,"block"])[0]%5,baseline=design@b,
                ld=ld,models=models,fixed=fixed,baseline_cov=baseline,bin=np.zeros(len(rows),int),
                truth_roots=[cholesky(.48*exp[r]+.17*g+.35*eye+sampling,lower=True) for r in exp],
                random_root=cholesky(exp[750]+eye*.01,lower=True),
                environment_root=cholesky(np.corrcoef(e,rowvar=False)+np.eye(5)*1e-8,lower=True),
                size=len(rows),groups=len(groups),n_individuals=int(select.sum()),
                blocks=int(groups.block.nunique()),heldout_markers=sum(sizes[c] for c in TARGET))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for key in ("calls","design","markers","output"):
        p.add_argument(f"--{key}",type=Path,required=True)
    p.add_argument("--reps",type=int,required=True)
    p.add_argument("--workers",type=int,default=8)
    p.add_argument("--seed",type=int,required=True)
    p.add_argument("--marker-seed",type=int,required=True)
    p.add_argument("--per-chrom",type=int,default=90)
    args=p.parse_args()
    args.output.mkdir(parents=True,exist_ok=True)
    receipt=args.output/"settings.json"
    cfg={key:str(value) if isinstance(value,Path) else value for key,value in vars(args).items()
         if key not in ("output","workers")}
    cfg["code_sha256"]=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    if receipt.exists() and json.loads(receipt.read_text())!=cfg:
        raise ValueError("Checkpoint settings mismatch")
    receipt.write_text(json.dumps(cfg,indent=2)+"\n")
    STATE.update(setup(args))
    with ProcessPoolExecutor(max_workers=args.workers,mp_context=multiprocessing.get_context("fork")) as pool:
        list(pool.map(replicate,[(i,args.seed,args.output,args.marker_seed) for i in range(args.reps)]))
    dat=pd.concat([pd.read_csv(args.output/f"rep_{i:04d}.tsv",sep="\t") for i in range(args.reps)])
    keys=["climate","mechanism","method","case"]
    dat.to_csv(args.output/"replicates.tsv",sep="\t",index=False)
    summary=[]
    for key,frame in dat.groupby(keys):
        row=dict(zip(keys,key),replicates=len(frame))
        for metric in ["any_rejection","mean_environment_fdp","nominal","tail","family_tail","coverage",
                       "active_coverage","directional_bias"]+[f"power_{a}" for a in EFFECTS]:
            x=frame[metric].dropna()
            if len(x):
                row[metric]=x.mean()
                row[metric+"_mcse"]=x.std(ddof=1)/np.sqrt(len(x))
                if metric=="any_rejection":
                    # Wilson binomial interval, including when no replicate rejects.
                    z=1.95996398454
                    center=(x.mean()+z*z/(2*len(x)))/(1+z*z/len(x))
                    half=z*np.sqrt(x.mean()*(1-x.mean())/len(x)+z*z/(4*len(x)**2))/(1+z*z/len(x))
                    row["any_rejection_low"],row["any_rejection_high"]=max(0,center-half),min(1,center+half)
        summary.append(row)
    pd.DataFrame(summary).to_csv(args.output/"summary.tsv",sep="\t",index=False)
    (args.output/"denominators.json").write_text(json.dumps(
        {k:STATE[k] for k in ("size","groups","blocks","n_individuals","heldout_markers")},indent=2)+"\n")


if __name__=="__main__":
    main()
