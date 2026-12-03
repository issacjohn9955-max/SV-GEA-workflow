"""Expanded joint BH families with transferable masks sampled from the actual panel."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import hashlib
import json
import multiprocessing
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.linalg import cholesky

from scan import ENV, distances, gram_latent, group_aggregation, group_batch, structural_grams, zscore
from study import summary

STATE={}


def simulate(item):
    rep,seed,out=item
    target=out/f"rep_{rep:05d}.tsv"
    if target.exists():
        return
    s=STATE
    rng=np.random.default_rng(np.random.SeedSequence([seed,rep]))
    length=(250,750,1500)[rep%3]
    covariance=.85*np.exp(-s["dist"]/length)+.15*np.eye(len(s["dist"]))
    climate=cholesky(covariance,lower=True)@rng.normal(size=(len(s["dist"]),5))@s["climate"].T
    env=zscore(s["onehot"]@climate)
    y=s["y"]
    n=y.shape[1]
    effect=np.zeros((5,n))
    ix=rng.choice(n,int(.03*n),replace=False)
    ec=rng.integers(0,5,len(ix))
    effect[ec,ix]=s["sd"][ix]*rng.choice([-.30,-.15,.15,.30],len(ix))
    data=[]
    for case in ("global_null","mixed"):
        b=effect if case=="mixed" else np.zeros_like(effect)
        response=y+env@b if case=="mixed" else y
        for mechanism,panels in (("complete",s["unmasked"]),("borrowed_actual_masks",s["panels"])):
            results=[np.full((5,n),np.nan) for _ in range(4)]
            rate=np.zeros(n)
            for ix,mask in panels:
                allele=y[np.ix_(mask,ix)].sum(axis=0)
                mac=np.minimum(allele,2*mask.sum()-allele)
                ix=ix[mac>=10]
                if not len(ix):
                    continue
                maf=mac[mac>=10]/(2*mask.sum())
                local,_=group_batch(response[np.ix_(mask,ix)],env[mask],s["onehot"][mask],3,s["group"],
                                    s["dist"],s["cov"][mask],maf)
                if local is not None:
                    for j,v in enumerate(local[:4]):
                        results[j][:,ix]=v
                rate[ix]=1-mask.mean()
            info=dict(rep=rep,chrom="even-autosomes",spatial_range_km=length,mechanism=mechanism,
                      family_size=n,mean_missing=float(rate.mean()))
            data.extend(summary("group_spatial_GLS",results,b,case,info,np.digitize(rate,[.0001,.025,.10])))
    partial=target.with_suffix(".partial")
    pd.DataFrame(data).to_csv(partial,sep="\t",index=False)
    partial.replace(target)
    print(f"completed replicate {rep}",flush=True)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for arg in ("calls","legacy","pca-markers","out"):
        p.add_argument(f"--{arg}",type=Path,required=True)
    p.add_argument("--size",type=int,default=12000)
    p.add_argument("--reps",type=int,default=144)
    p.add_argument("--seed",type=int,default=792125)
    p.add_argument("--workers",type=int,default=12)
    p.add_argument("--include-pca-markers",action="store_true")
    a=p.parse_args()
    a.out.mkdir(parents=True,exist_ok=True)
    receipt=a.out/"settings.json"
    settings={k:str(v) if isinstance(v,Path) else v for k,v in vars(a).items() if k!="workers"}
    settings["source_sha256"]=hashlib.sha256(Path(__file__).read_bytes()+Path(__file__).with_name("scan.py").read_bytes()).hexdigest()
    if receipt.exists() and json.loads(receipt.read_text())!=settings:
        raise ValueError("Simulation changed")
    receipt.write_text(json.dumps(settings,indent=2)+"\n")
    dose=np.load(a.calls/"dosage.npy",mmap_mode="r")
    audit=pd.read_csv(a.calls/"allele_audit.tsv.gz",sep="\t",dtype={"chrom":str})
    meta=pd.read_csv(a.legacy/"individual_design.tsv",sep="\t",index_col="id")
    group=pd.read_csv(a.legacy/"group_design.tsv",sep="\t",index_col="id")
    _,onehot=group_aggregation(meta,group)
    d=distances(group)
    marker=pd.read_csv(a.pca_markers,sep="\t",usecols=["marker"]).marker
    _,grams,_=structural_grams(dose,audit,marker)
    odd=[str(i) for i in range(1,40,2)]
    even=[str(i) for i in range(2,40,2)]
    bank=sum(grams[k] for k in grams if k in odd)
    fixed=meta[[f"PC{i}" for i in range(1,6)]+["lon","lat"]].to_numpy()
    latent,_,_=gram_latent(bank,fixed,20)
    cov=np.column_stack((fixed,latent[:,:20]))
    rng=np.random.default_rng(a.seed+777)
    clean=audit.chrom.isin(even)&audit.variable&audit.mac.ge(15)&audit.haploid_calls.eq(0)
    use=clean & audit.n_called.eq(len(meta))
    if not a.include_pca_markers:
        use &= ~audit.locus.isin(marker)
    eligible=np.flatnonzero(use)
    idx=np.sort(rng.choice(eligible,min(len(eligible),a.size),replace=False))
    y=dose[idx].T.astype(float)
    ok=np.ones(len(meta),dtype=bool)
    panels=[]
    for group_index, ix in enumerate(np.array_split(np.arange(len(idx)),16)):
        if group_index%4==0:
            mask=ok.copy()
        else:
            lo,hi=((.01,.025),(.025,.10),(.10,.25))[group_index%4-1]
            m=1-audit.n_called.to_numpy()/len(meta)
            choices=np.flatnonzero(clean&(m>=lo)&(m<hi))
            mask=np.isfinite(dose[rng.choice(choices)])
        panels.append((ix,mask))
    STATE.update(y=y,sd=y.std(axis=0,ddof=1),cov=cov,dist=d,climate=cholesky(
        np.corrcoef(group[ENV].to_numpy().T),lower=True),onehot=onehot,group=group,
        panels=panels,unmasked=[(np.arange(len(idx)),ok)])
    (a.out/"denominators.json").write_text(json.dumps(dict(family=len(idx),profiles=len(panels),
        mask_rates=[float(1-m.mean()) for _,m in panels],pca_overlapping=int(audit.iloc[idx].locus.isin(marker).sum())),indent=2)+"\n")
    with ProcessPoolExecutor(max_workers=a.workers,mp_context=multiprocessing.get_context("fork")) as pool:
        list(pool.map(simulate,[(r,a.seed,a.out) for r in range(a.reps)]))
    tmp=a.out/"results.partial"
    pd.concat([pd.read_csv(a.out/f"rep_{r:05d}.tsv",sep="\t") for r in range(a.reps)],
              ignore_index=True).to_csv(tmp,sep="\t",index=False)
    tmp.replace(a.out/"results.tsv")


if __name__=="__main__":
    main()
