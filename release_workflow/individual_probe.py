"""Small fixed-exposure PC5/K10 simulation of individual score covariances."""
import argparse
import json
import os
from pathlib import Path

for name in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ[name]="1"

import numpy as np
import pandas as pd
from scipy.linalg import cholesky, qr
from scipy.stats import median_abs_deviation

from release_common import ROOT, engine, get_paths, validate_config
from marginal import configure_state, STATE


def trial(cfg,env_name,full,mask,genotypes,rng,reps):
    state=STATE
    x=engine.zscore(state["env"][env_name].to_numpy())
    pc,k=cfg["work_spec"]
    nuisance=state["explicit"][pc]
    latent=engine.gram_latent(full,np.column_stack((x,nuisance)),k)[0][:,:k]
    design=np.column_stack((np.ones(mask.sum()),x[mask],
                            engine.zscore(np.column_stack((nuisance,latent))[mask])))
    group=state["onehot"][mask]
    local=np.flatnonzero(group.any(axis=0))
    group=group[:,local]
    ids=group.argmax(1)
    cov=.70*np.exp(-state["dist"][np.ix_(local,local)]/750)+.30*np.eye(len(local))
    root=cholesky(cov,lower=True)
    q,_=qr(design[:,np.r_[0,2:design.shape[1]]],mode="economic")
    y=genotypes[mask]
    fitted=q@(q.T@y)
    resid=y-fitted
    scale=np.maximum(median_abs_deviation(resid,axis=0,scale="normal"),resid.std(axis=0,ddof=1)*.5)
    marker_corr=np.corrcoef(resid,rowvar=False)
    marker_factor=cholesky(.8*marker_corr+.2*np.eye(y.shape[1]),lower=True)
    rep_rows=[]
    for r in range(reps):
        im=rng.normal(size=y.shape)@marker_factor.T
        space=root@rng.normal(size=(len(local),y.shape[1]))@marker_factor.T
        error=(.70*space[ids]+.55*im)*scale
        truth=np.zeros(y.shape[1])
        chosen=rng.choice(len(truth),6,replace=False)
        truth[chosen]=.8*scale[chosen]*rng.choice([-1,1],len(chosen))
        for case,b in (("null",np.zeros_like(truth)),("mixed",truth)):
            outcome=fitted+error+x[mask,None]*b
            _,beta,influence,resid=engine.fit(design,outcome)
            dof=len(design)-design.shape[1]
            se2=(influence[1]@influence[1])*np.sum(resid**2,axis=0)/dof
            raw=engine.estimates(beta[1],se2,dof)
            variants=[("LFMM2_derived_OLS",*raw)]
            variants.extend((m,p[0],est[0],half[0],df[0]) for m,p,est,half,df in
                        engine.covariance_tests(design,outcome,ids,state["kernel"],local,n_exposures=1))
            for method,p,est,half,_ in variants:
                qv=engine.false_discovery_control(p)
                positive=qv<=.05
                null=b==0
                rep_rows.append(dict(environment=env_name,rep=r,case=case,method=method,
                    group_count=len(local),individual_count=int(mask.sum()),loci=len(b),
                    fdp=(positive&null).sum()/max(1,positive.sum()),any_false=float((positive&null).any()),
                    nominal_null_p05=np.mean(p[null]<=.05),
                    coverage=np.mean(abs(b-est)<=half),
                    power=np.mean(positive[~null]) if (~null).any() else np.nan))
    return rep_rows


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data-root",type=Path,required=True)
    p.add_argument("--environment",type=Path,default=ROOT/"docs/multi_environment/data/environment")
    p.add_argument("--preparation",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    a.mode="validation"
    cfg=validate_config()
    paths,_,env,defs,meta,audit,catalog,dose,pc=get_paths(a,cfg)
    a.out.mkdir(parents=True,exist_ok=True)
    with np.load(a.preparation/"gram.npz") as cache:
        matrices=[cache["total"],cache["5"]]
    avg,onehot=engine.group_aggregation(meta,env)
    configure_state(cfg,meta,env,pc,dose,audit,avg,onehot,matrices[0],{"5":matrices[1]})
    rng=np.random.default_rng(96115320)
    eligible=audit.chrom.eq("5")&audit.mac.ge(30)&audit.variable&audit.n_called.eq(len(meta))
    idx=rng.choice(np.flatnonzero(eligible),48,replace=False)
    genotypes=dose[idx].T.astype(float)
    masks={"complete":np.ones(len(meta),bool)}
    partial=audit.chrom.eq("5")&audit.n_called.between(900,1350)&audit.mac.ge(30)
    for i in rng.permutation(np.flatnonzero(partial)):
        mask=np.isfinite(dose[i])
        if (onehot[mask].sum(0)>0).sum()>=60:
            masks["borrowed_mask"]=mask
            break
    rows=[]
    full=matrices[0]-matrices[1]
    for exposure in ("bio3","bio15","bio18"):
        for label,mask in masks.items():
            r=trial(cfg,exposure,full,mask,genotypes,rng,64)
            rows.extend({**v,"mask":label} for v in r)
            engine.log(f"PC5/K10 calibration probe {exposure}/{label} complete")
    data=pd.DataFrame(rows)
    keys=["environment","case","method","mask"]
    columns=["fdp","any_false","nominal_null_p05","coverage","power"]
    agg=data.groupby(keys)
    summary=agg[columns].mean().join(agg[columns].sem().add_suffix("_mcse")).join(
        agg.size().rename("replicates")).reset_index()
    engine.atomic_tsv(data,a.out/"replicates.tsv.gz")
    engine.atomic_tsv(summary,a.out/"summary.tsv")
    engine.atomic_json({"scope":"48 Chr5 ALT; fixed true climates; continuous genotype response; no formal acceptance",
                       "pc":5,"k":10,"replicates":64,"production":False,"seed":96115320,
                       "summary_sha256":engine.sha(a.out/"summary.tsv")},a.out/"complete.json")


if __name__=="__main__":
    main()
