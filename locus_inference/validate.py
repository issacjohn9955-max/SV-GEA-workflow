"""Independent null and mixed-effect checks with locus-specific missing genotypes."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import hashlib
import json
import multiprocessing
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.linalg import cholesky
from scipy.special import expit

from scan import (ENV, MIN_BLOCKS, MIN_GROUPS, MIN_INDIVIDUALS, MIN_MAC, covariance_tests,
                  distances, gram_latent, group_aggregation, group_batch, locus_patterns,
                  structural_grams, zscore)
from study import summary

STATE={}
METHODS=("LFMM2_CR2","LFMM2_spatial_500","group_spatial_GLS")


def missing_patterns(rng,y,env,fixed,scenario):
    mask=np.isfinite(y)
    if scenario in ("complete","observed"):
        return mask
    n,p=y.shape
    affected=np.arange(p)%4!=0
    if scenario=="MNAR":
        # Selection depends jointly on unobserved dosage and tested environment.
        # With no missingness this mechanism has zero direct biological effect.
        z=(y-y.mean(axis=0))/np.maximum(y.std(axis=0),.3)
        mag=1.10*env[:,[0]]*np.clip(z,-2.5,2.5)
        risk=expit(-2.45 + mag + .35*fixed[:,[0]])
        mask[:,affected]=rng.uniform(size=(n,affected.sum()))>=risk[:,affected]
    else:
        for j in range(8):
            ix=affected&(np.arange(p)//4%8==j)
            base=(-2.85,-1.55)[j%2]
            risk=expit(base)
            if scenario=="MAR":
                risk=expit(base+.8*env[:,0]+.55*fixed[:,0])
            mask[:,ix]=(rng.uniform(size=n)>=risk)[:,None]
    return mask


def association(y0,y1,valid,env,cov,group_cov,s):
    indices=np.arange(y0.shape[1])
    output={m:[np.full((5,len(indices)),np.nan) for _ in range(4)] for m in METHODS}
    g=s["group"]
    for ix,mask in locus_patterns(np.where(valid,y0,np.nan).T,indices):
        incidence=s["onehot"][mask]
        groups=np.flatnonzero(incidence.any(axis=0))
        if mask.sum()<MIN_INDIVIDUALS or len(groups)<MIN_GROUPS or g.iloc[groups].block.nunique()<MIN_BLOCKS:
            continue
        proposed=y0[np.ix_(mask,ix)]
        mac=np.minimum(proposed.sum(axis=0),2*len(proposed)-proposed.sum(axis=0))
        good=(mac>=MIN_MAC)&(np.ptp(proposed,axis=0)>0)
        ix=ix[good]
        if not len(ix):
            continue
        maf=mac[good]/(2*len(proposed))
        y=y1[np.ix_(mask,ix)]
        design=np.column_stack((np.ones(mask.sum()),env[mask],zscore(cov[mask])))
        acc={}
        if np.linalg.matrix_rank(design)==design.shape[1]:
            try:
                for name,p,b,h,df in covariance_tests(design,y,incidence[:,groups].argmax(axis=1),s["kernel"],groups):
                    acc[name]=(p,b,h,df[:,None])
            except ValueError as exc:
                if str(exc)!="Cluster leverage prevents CR2 adjustment":
                    raise
        grp,_=group_batch(y,env[mask],incidence,3,g,s["dist"],group_cov[mask],maf)
        if grp is not None:
            acc["group_spatial_GLS"]=grp[:4]
        for name,result in acc.items():
            for k,value in enumerate(result):
                output[name][k][:,ix]=value
    return output


def worker(item):
    rep,seed,out=item
    target=out/f"rep_{rep:05d}.tsv"
    if target.exists():
        return
    rng=np.random.default_rng(np.random.SeedSequence([seed,rep]))
    s=STATE
    length=(250,750,1500)[rep%3]
    chrom=("1","5","10","22")[(rep//3)%4]
    spatial=.85*np.exp(-s["dist"]/length)+.15*np.eye(len(s["dist"]))
    e=cholesky(spatial,lower=True)@rng.normal(size=(len(spatial),5))
    e=e@s["climate"].T
    env=zscore(s["onehot"]@e)
    training=s["gram"]-s["grams"].get(chrom,0)
    u,_,_=gram_latent(training,np.column_stack((env,s["fixed"])),20)
    v=s["group_nuisance"][chrom]
    cov=np.column_stack((s["fixed"],u[:,:20]))
    base=s["base"][chrom]
    data=[]
    for scenario in s["scenarios"]:
        y0=base["observed"] if scenario=="observed" else base["complete"]
        # For simulated genotype-dependent selection the same latent dropout
        # mechanism is applied to the realized outcome in each case.
        sd=np.nanstd(y0,axis=0,ddof=1)
        effect=np.zeros((5,y0.shape[1]))
        ix=rng.choice(y0.shape[1],max(10,int(.04*y0.shape[1])),replace=False)
        ec=rng.integers(0,5,len(ix))
        effect[ec,ix]=sd[ix]*rng.choice([-.30,-.15,.15,.30],len(ix))
        mask_seed=int(rng.integers(2**31))
        for case in ("global_null","mixed"):
            b=effect if case=="mixed" else np.zeros_like(effect)
            y1=y0+env@b if case=="mixed" else y0
            mask=missing_patterns(np.random.default_rng(mask_seed),y1,env,s["fixed"],scenario)
            results=association(y0,y1,mask,env,cov,v,s)
            missing=1-mask.mean(axis=0)
            strata=np.digitize(missing,[.0001,.025,.10,.25])
            info=dict(rep=rep,chrom=chrom,spatial_range_km=length,mechanism=scenario,
                      family_size=y0.shape[1],mean_missing=float(missing.mean()))
            for name, result in results.items():
                # Bins describe missingness, while every P value enters the
                # same per-environment family regardless of call rate.
                metrics=list(summary(name,result,b,case,info,strata.clip(max=3)))
                for j,row in enumerate(metrics):
                    beta=result[1][j]
                    included=(b[j]!=0)&np.isfinite(beta)
                    row["bias_testable_signal"]=int(included.sum())
                    row["directional_error_sum"]=float(np.sum((beta[included]-b[j,included])*np.sign(b[j,included])))
                    row["abs_true_sum"]=float(np.sum(abs(b[j,included])))
                data.extend(metrics)
    tmp=target.with_suffix(".partial")
    pd.DataFrame(data).to_csv(tmp,sep="\t",index=False)
    tmp.replace(target)
    print(f"completed replicate {rep}",flush=True)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for arg in ("calls","legacy","pca-markers","out"):
        p.add_argument(f"--{arg}",type=Path,required=True)
    p.add_argument("--size",type=int,required=True)
    p.add_argument("--reps",type=int,required=True)
    p.add_argument("--seed",type=int,required=True)
    p.add_argument("--workers",type=int,default=16)
    p.add_argument("--scenarios",nargs="+",choices=("complete","observed","MCAR","MAR","MNAR"),
                   default=["complete","observed","MCAR","MAR","MNAR"])
    a=p.parse_args()
    a.out.mkdir(parents=True,exist_ok=True)
    settings={k:str(v) if isinstance(v,Path) else v for k,v in vars(a).items() if k!="workers"}
    settings["source_sha256"]=hashlib.sha256(Path(__file__).read_bytes()+Path(__file__).with_name("scan.py").read_bytes()).hexdigest()
    receipt=a.out/"settings.json"
    if receipt.exists() and json.loads(receipt.read_text())!=settings:
        raise ValueError("Simulation changed after checkpoint")
    receipt.write_text(json.dumps(settings,indent=2)+"\n")
    dose=np.load(a.calls/"dosage.npy",mmap_mode="r")
    audit=pd.read_csv(a.calls/"allele_audit.tsv.gz",sep="\t",dtype={"chrom":str})
    meta=pd.read_csv(a.legacy/"individual_design.tsv",sep="\t",index_col="id")
    group=pd.read_csv(a.legacy/"group_design.tsv",sep="\t",index_col="id")
    _,onehot=group_aggregation(meta,group)
    dist=distances(group)
    marker=pd.read_csv(a.pca_markers,sep="\t",usecols=["marker"]).marker
    gram,grams,sizes=structural_grams(dose,audit,marker)
    fixed=meta[[f"PC{i}" for i in range(1,6)]+["lon","lat"]].to_numpy()
    rng=np.random.default_rng(np.random.SeedSequence([a.seed,33233]))
    clean=audit.mac.ge(15)&audit.variable&audit.haploid_calls.eq(0)&~audit.locus.isin(marker)
    base,nuisance={},{}
    for chrom in ("1","5","10","22"):
        local=clean&audit.chrom.eq(chrom)
        complete=np.flatnonzero(local&audit.n_called.eq(len(meta)))
        missing=np.flatnonzero(local&audit.n_called.lt(len(meta)))
        nc=min(len(complete),a.size)
        v0=rng.choice(complete,nc,replace=False)
        ids=[v0[:nc//2]]
        rates=audit.original_missing_fraction.to_numpy()
        for lo,hi in ((0,.025),(.025,.10),(.10,1.01)):
            pool=missing[(rates[missing]>=lo)&(rates[missing]<hi)]
            ids.append(rng.choice(pool,min(len(pool),nc//6),replace=False))
        pair=np.concatenate(ids)
        base[chrom]={"complete":dose[np.sort(v0)].T.astype(float),"observed":dose[np.sort(pair)].T.astype(float)}
        latent,_,_=gram_latent(gram-grams.get(chrom,0),fixed,20)
        nuisance[chrom]=np.column_stack((fixed,latent[:,:20]))
    STATE.update(base=base,fixed=fixed,group=group,group_nuisance=nuisance,gram=gram,grams=grams,
                 climate=cholesky(np.corrcoef(group[ENV].to_numpy().T),lower=True),
                 scenarios=a.scenarios,onehot=onehot,dist=dist,
                 kernel=.95*np.exp(-dist/500)+.05*np.eye(len(dist)))
    with ProcessPoolExecutor(max_workers=a.workers,mp_context=multiprocessing.get_context("fork")) as pool:
        list(pool.map(worker,[(r,a.seed,a.out) for r in range(a.reps)]))
    tmp=a.out/"results.partial"
    pd.concat([pd.read_csv(a.out/f"rep_{r:05d}.tsv",sep="\t") for r in range(a.reps)],
              ignore_index=True).to_csv(tmp,sep="\t",index=False)
    tmp.replace(a.out/"results.tsv")


if __name__=="__main__":
    main()
