"""Independent stress test with observed exposures and simulated genotype residuals."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import hashlib
import json
import multiprocessing
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.linalg import cholesky, qr
from scipy.stats import false_discovery_control

from study import RANGES, setup, summary, gram_latent, zscore
from methods import gls_test

STATE = {}


def worker(item):
    rep,seed,out = item
    target=out/f"rep_{rep:05d}.tsv"
    if target.exists():
        return
    s=STATE
    rng=np.random.default_rng(np.random.SeedSequence([seed,rep]))
    length = RANGES[rep%3]
    heterogeneous = bool((rep//3)%2)
    spatial = np.exp(-s["dist"]/length)
    sampling = np.diag(18/s["counts"])
    group_error = .65*spatial+.35*np.eye(len(spatial))
    if heterogeneous:
        # Moderate difference in residual scale across spatial regions.
        scale = np.where(s["latitude"] >= np.median(s["latitude"]),1.25,.8)
        group_error *= np.outer(scale,scale)
    lower = cholesky(group_error+sampling,lower=True)
    innovation = rng.standard_normal((len(spatial),len(spatial)))
    tail_scale = np.ones(len(spatial))
    if heterogeneous:
        # Student-like environmental group shocks, standardized to unit variance.
        tail_scale = np.sqrt(6/rng.chisquare(8,size=len(spatial)))
        innovation *= tail_scale[:,None]
    oracle_cov = (lower*tail_scale**2)@lower.T
    correlated_error = (lower@innovation/np.sqrt(len(spatial)))@s["ld"]
    base = s["fitted"]+correlated_error
    sd=np.std(base,axis=0,ddof=1)
    active = rng.choice(base.shape[1],int(base.shape[1]*.03),replace=False)
    climate = rng.integers(0,5,len(active))
    effect = np.zeros((5,base.shape[1]))
    amplitudes = rng.choice([-.40,-.20,.20,.40],len(active))
    effect[climate,active] = sd[active]*amplitudes
    info=dict(rep=rep,length=length,climate_correlated=True,pc_aligned=True,clustered_signal=False,
              heterogeneous=heterogeneous)
    records=[]
    for case in ("global_null","mixed"):
        b = effect if case=="mixed" else np.zeros_like(effect)
        y = base+s["exposure"]@b if case=="mixed" else base
        for name, covariances in (("group_spatial_GLS",s["gls_cov"]),("group_GLS_covariance_oracle",[oracle_cov]*4)):
            result=gls_test(s["exposure"],s["group_cov"],y,covariances,s["maf_bin"])
            batch = list(summary(name,result,b,case,info,s["maf_bin"]))
            if case == "mixed":
                for j,row in enumerate(batch):
                    p = result[0][j]
                    valid = np.isfinite(p)
                    reject = np.zeros(len(p),dtype=bool)
                    reject[valid] = false_discovery_control(p[valid]) < .05
                    for strength,value in (("weak",.20),("strong",.40)):
                        tested = active[(climate==j)&(np.abs(amplitudes)==value)]
                        row[f"{strength}_count"] = len(tested)
                        row[f"{strength}_recovered"] = int(reject[tested].sum())
            records.extend(batch)
    temporary=target.with_suffix(".partial")
    pd.DataFrame(records).to_csv(temporary,sep="\t",index=False)
    temporary.replace(target)
    print(f"completed replicate {rep}",flush=True)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--inputs",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--reps",type=int,default=144)
    p.add_argument("--seed",type=int,default=2519217)
    p.add_argument("--workers",type=int,default=12)
    p.add_argument("--size",type=int,default=6300)
    p.add_argument("--mode",choices=("cross_chromosome","in_sample"),default="cross_chromosome")
    a=p.parse_args()
    a.output.mkdir(parents=True,exist_ok=True)
    receipt=a.output/"settings.json"
    settings={"reps":a.reps,"seed":a.seed,"inputs":str(a.inputs),"size":a.size,"mode":a.mode,
              "scenario":"fixed climate outcome simulation"}
    settings["source_sha256"]=hashlib.sha256(Path(__file__).read_bytes()+
                                             Path(__file__).with_name("study.py").read_bytes()+
                                             Path(__file__).with_name("methods.py").read_bytes()).hexdigest()
    if receipt.exists() and json.loads(receipt.read_text())!=settings:
        raise ValueError("Checkpoint settings differ")
    receipt.write_text(json.dumps(settings,indent=2)+"\n")
    s=setup(a.inputs,a.size,5,20,951022,a.mode,0)
    g = pd.read_csv(a.inputs/"group_design.tsv",sep="\t",index_col="id")
    climate = ["bio3","bio15","bio18","wind","srad"]
    exposure = s["avg"]@zscore(s["onehot"]@g[climate].to_numpy())
    latent,_,_=gram_latent(s["gram"],s["xcov"],20)
    cov = np.column_stack((s["group_x"],s["avg"]@latent[:,:20]))
    q, _ = qr(np.column_stack((np.ones(len(cov)),zscore(cov))),mode="economic")
    fitted = q@(q.T@s["group_y"])
    ld = s["group_y"]-fitted
    s.update(exposure=exposure,group_cov=cov,ld=ld,fitted=fitted,
             counts=s["onehot"].sum(axis=0),latitude=g.lat.to_numpy())
    STATE.update(s)
    (a.output/"denominators.json").write_text(json.dumps(s["summary"],indent=2)+"\n")
    with ProcessPoolExecutor(max_workers=a.workers,mp_context=multiprocessing.get_context("fork")) as pool:
        list(pool.map(worker,[(i,a.seed,a.output) for i in range(a.reps)]))
    temp=a.output/"results.partial"
    pd.concat([pd.read_csv(a.output/f"rep_{i:05d}.tsv",sep="\t") for i in range(a.reps)],
              ignore_index=True).to_csv(temp,sep="\t",index=False)
    temp.replace(a.output/"results.tsv")


if __name__=="__main__":
    main()
