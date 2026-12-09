"""Bounded LOCO GEA calibration pilot using true genotypes and synthetic exposures/effects."""
import argparse
import math
import time

import numpy as np
import pandas as pd
import torch
from scipy.linalg import cholesky, solve_triangular
from scipy.spatial.distance import cdist
from scipy.stats import t, spearmanr
from sklearn.decomposition import PCA
from torch.nn import functional as F
from threadpoolctl import threadpool_limits

from optimize.ld import Evidence,LdEncoder
from scaling.train import sequence
from src.common import CFG,MECHANISMS,NA,PRIVATE,digest,load_panel,log,write_json
from src.evaluation.representation import genotype_pc
from src.training.train import save,split_indices
from .train import ROOT,SPEC

R=ROOT/"results"
CANDIDATE_CHROM=22
STEPS=360
SEED=SPEC["seed"]+962


def train_loco(panel,train,fold):
    keep=panel["chrom"]!=CANDIDATE_CHROM
    off={"gt":panel["gt"][:,keep]}
    off.update({key:panel[key][keep] for key in ("chrom","bp","kind","sv_length","gap")})
    seq=sequence(off,train,SPEC["context"])
    ev=Evidence(seq,train,panel["component"],SPEC)
    model=LdEncoder(CFG|SPEC["sizes"]["small"],SPEC)
    path=ROOT/"checkpoints"/f"loco_chr22_fold{fold}.pt"
    sha=digest(PRIVATE/"panel.npz")
    if path.exists():
        saved=torch.load(path,weights_only=True)
        if saved["sha"]!=sha or saved["spec"]!=SPEC or saved["steps"]!=STEPS:
            raise ValueError("LOCO weights do not match the registered pilot")
        model.load_state_dict(saved["state"])
        return model.eval(),seq,ev
    opt=torch.optim.AdamW(model.parameters(),lr=.001,weight_decay=.01)
    rng=np.random.default_rng(SEED+10*fold)
    tick=time.monotonic()
    log(f"LOCO Chr22: {len(train)} training birds, {sum(keep)} off-chromosome loci")
    for u in range(STEPS):
        rate=.001*min(1.,(u+1)/90)*(.20+.80*(1+math.cos(math.pi*u/STEPS))/2)
        opt.param_groups[0]["lr"]=rate
        s=rng.choice(train,SPEC["batch"])
        w=rng.integers(len(seq.windows),size=len(s))
        x,y,mask=seq.get(s,w,rng.integers(len(MECHANISMS),size=len(s)),rng)
        xt,meta=ev.tensors(s,w,x,True)
        loss=F.cross_entropy(model(xt,meta)[mask],torch.tensor(y[mask],dtype=torch.long))
        opt.zero_grad(set_to_none=True)
        loss.backward()
        torch.nn.utils.clip_grad_norm_(model.parameters(),1.,error_if_nonfinite=True)
        opt.step()
        if (u+1)%90==0:
            log(f"LOCO update {u+1}/{STEPS}, loss {loss.item():.5f}")
    save(path,dict(state=model.state_dict(),sha=sha,spec=SPEC,steps=STEPS))
    write_json(R/("gea_training.json" if fold==0 else f"gea_fold{fold}_training.json"),dict(seconds=time.monotonic()-tick,train_birds=len(train),loci=int(keep.sum()),
                                          candidate_chromosome=CANDIDATE_CHROM,steps=STEPS))
    return model.eval(),seq,ev


def embedding(model,seq,ev,ids):
    d=model.head.in_features
    out=np.zeros((len(ids),d),dtype="f")
    n=np.zeros(len(ids),dtype=np.int64)
    saved=None
    def hook(_module, args):
        nonlocal saved
        saved=args[0]
    hook_id=model.head.register_forward_pre_hook(hook)
    try:
        with torch.inference_mode():
            for w in range(len(seq.windows)):
                for start in range(0,len(ids),32):
                    sl=slice(start,start+32)
                    s=ids[sl]
                    x=seq.g[s,w]
                    xt,meta=ev.tensors(s,np.full(len(s),w),x,False)
                    model(xt,meta)
                    observed=x<NA
                    out[sl]+=(saved.numpy()*observed[:,:,None]).sum(1)
                    n[sl]+=observed.sum(1)
    finally:
        hook_id.remove()
    return out/np.maximum(n,1)[:,None]


def group_means(values,labels,groups):
    return np.stack([np.nanmean(values[labels==group],axis=0) for group in groups])


def standard(x):
    return (x-x.mean(0))/np.maximum(x.std(0),1e-8)


def sphere(lon,lat):
    a,b=np.deg2rad(lon),np.deg2rad(lat)
    return np.column_stack((np.cos(b)*np.cos(a),np.cos(b)*np.sin(a),np.sin(b)))


def bh(p,alpha=.10):
    order=np.sort(p)
    ok=np.flatnonzero(order<=alpha*np.arange(1,len(p)+1)/len(p))
    return p<=order[ok[-1]] if len(ok) else np.zeros(len(p),dtype=bool)


def regression_setup(design,sqrt):
    q,_=np.linalg.qr(solve_triangular(sqrt,design,lower=True))
    def residual(x):
        whiten=solve_triangular(sqrt,x,lower=True)
        return whiten-q@(q.T@whiten)
    return residual,len(design)-design.shape[1]-1


def residualized_embedding(seq,e,train,test):
    """Project out technical variation using coefficients fit without held-out birds."""
    chrom=seq.features["chrom"][:,0].numpy()
    fields=[]
    for c in np.unique(chrom):
        idx=seq.windows[chrom==c].ravel()
        idx=idx[idx>=0]
        frac=(seq.gt[:,idx]==NA).mean(1)
        fields.extend((frac,frac**2))
    raw=np.column_stack(fields)
    a,b=raw[train],raw[test]
    mean,sd=a.mean(0),np.maximum(a.std(0),1e-8)
    a,b=(a-mean)/sd,(b-mean)/sd
    weights=np.linalg.solve(a.T@a+8*np.eye(a.shape[1]),a.T@(e[:len(train)]-e[:len(train)].mean(0)))
    return e-np.vstack((a,b))@weights


def evaluate_spatial(panel,train,test,seq,ev,model,fold,*,traditional_train=None,tag=None,
                     extra_equal_df=False,residualize=None):
    if traditional_train is None:
        traditional_train=train
    env=pd.read_csv(PRIVATE/"environment.tsv",sep="\t").set_index("group")
    group=panel["group"][test]
    groups=np.unique(group)
    geo=env.loc[groups]
    coords=sphere(geo.lon.to_numpy(),geo.lat.to_numpy())
    distances=6371*cdist(coords,coords)
    e=embedding(model,seq,ev,np.r_[train,test])
    p_model=PCA(n_components=3,svd_solver="full").fit(e[:len(train)])
    trans_test=group_means(p_model.transform(e[len(train):]),group,groups)
    pc,_=genotype_pc(seq.gt,traditional_train,k=8)
    pc_test=group_means(pc[test],group,groups)
    raw_missing=(seq.gt[test]==NA).mean(1)
    missing=group_means(raw_missing,group,groups)[:,None]
    baseline=np.column_stack((np.ones(len(groups)),standard(coords),standard(pc_test[:,:5])))
    formulas={"PC5":baseline,"PC8":np.column_stack((baseline,standard(pc_test[:,5:8]))),
              "PC5_missing":np.column_stack((baseline,standard(missing))),
              "PC5_LOCO":np.column_stack((baseline,standard(trans_test)))}
    rescue=None
    if (fold!=0 if residualize is None else residualize):
        filtered=residualized_embedding(seq,e,train,test)
        pca=PCA(n_components=3,svd_solver="full").fit(filtered[:len(train)])
        rescue=group_means(pca.transform(filtered[len(train):]),group,groups)
        formulas["PC5_LOCO_resid"]=np.column_stack((baseline,standard(rescue)))
        if extra_equal_df:
            formulas["PC2_LOCO_resid"]=np.column_stack((baseline[:,:6],standard(rescue)))
    candidate=panel["gt"][test][:,panel["chrom"]==CANDIDATE_CHROM]
    # No climate or association result is used to choose candidate rows.
    count=np.stack([(candidate[group==g]!=NA).sum(0) for g in groups])
    dose=np.stack([np.where(candidate[group==g]<NA,candidate[group==g],0).sum(0) for g in groups])
    sites=np.flatnonzero((count.min(0)>=2)&(dose.sum(0)>0))
    y=dose[:,sites]/count[:,sites]
    informative=(y.std(0)>.05)&(y.mean(0)>.04)&(y.mean(0)<1.96)
    y=standard(y[:,informative])
    if y.shape[1]<30:
        raise RuntimeError("Fewer than 30 informative variants in the pilot")
    rng=np.random.default_rng(SEED+1+10*fold)
    if y.shape[1]>160:
        y=y[:,np.sort(rng.choice(y.shape[1],160,replace=False))]
    log(f"LOCO calibration on {len(test)} held-out birds / {len(groups)} groups, {y.shape[1]} Chr22 SV")
    ancestry=standard(pc_test[:,0])
    technical=standard(missing[:,0])
    # Preregistered stress test, not a fitted model of chicken climate.
    output=[]
    for scale in (750,1500):
        corr=.65*np.exp(-distances/scale)+.35*np.eye(len(groups))
        factor=cholesky(corr,lower=True)
        fitted={name:regression_setup(design,factor) for name,design in formulas.items()}
        for rep in range(200):
            x=standard(.85*ancestry+.35*technical+factor@rng.normal(size=len(groups)))
            sites=rng.choice(y.shape[1],size=min(12,y.shape[1]//5),replace=False)
            for amount in (0.,.60,.95):
                truth=np.zeros(y.shape[1])
                if amount:
                    truth[sites]=amount*np.where(np.arange(len(sites))%2==0,1.,-1.)
                outcome=y+x[:,None]*truth
                for name,(f,df) in fitted.items():
                    xx,yy=f(x),f(outcome)
                    xx2=xx@xx
                    b=(xx@yy)/xx2
                    err=yy-xx[:,None]*b
                    s=np.sqrt(np.sum(err**2,axis=0)/(df*xx2))
                    ps=2*t.sf(np.abs(b/s),df)
                    select=bh(ps)
                    real=truth!=0
                    in_ci=np.abs(b-truth)<=t.ppf(.975,df)*s
                    output.append(dict(scale_km=scale,replicate=rep,effect=amount,model=name,
                        nominal_null_rate=float((ps[~real]<.05).mean()),
                        false_discovery_fraction=float((select&~real).sum()/max(1,select.sum())),
                        discoveries=int(select.sum()),
                        power=float(select[real].mean()) if real.any() else np.nan,
                        effect_bias=float((b[real]-truth[real]).mean()) if real.any() else np.nan,
                        effect_abs_error=float(np.abs(b[real]-truth[real]).mean()) if real.any() else np.nan,
                        ci_coverage=float(in_ci[real].mean() if real.any() else in_ci.mean())))
    frame=pd.DataFrame(output)
    stem=tag or ("gea" if fold==0 else f"gea_fold{fold}")
    frame.to_csv(R/f"{stem}_simulation_replicates.tsv",sep="\t",index=False)
    metrics=frame.groupby(["scale_km","effect","model"]).agg(replicates=("replicate","count"),
       null_rate=("nominal_null_rate","mean"),fdr=("false_discovery_fraction","mean"),
       power=("power","mean"),effect_bias=("effect_bias","mean"),effect_abs_error=("effect_abs_error","mean"),
       ci_coverage=("ci_coverage","mean")).reset_index()
    metrics.to_csv(R/f"{stem}_simulation_metrics.tsv",sep="\t",index=False)
    write_json(R/f"{stem}_audit.json",dict(fold=fold,groups=len(groups), test_birds=len(test), train_birds=len(train),
      test_blocks=int(len(set(panel["block"][test]))),target_loci=y.shape[1],target_chromosome=CANDIDATE_CHROM,
      replication_per_scale=200,confidence_level=.95,bh_q=.10,
      held_out_missing_spearman=[float(spearmanr(trans_test[:,i],missing[:,0]).statistic) for i in range(3)],
      residualized_missing_spearman=[float(spearmanr(rescue[:,i],missing[:,0]).statistic) for i in range(3)] if rescue is not None else None,
      excluded_shared_components=True))
    log("Completed spatial GEA pilot without environment labels in pretraining")


def main(fold):
    torch.set_num_threads(10)
    torch.set_num_interop_threads(1)
    torch.manual_seed(SEED+10*fold)
    panel=load_panel()
    train,_,test=split_indices(panel,f"fold{fold}")
    assert set(panel["component"][train]).isdisjoint(panel["component"][test])
    assert set(panel["block"][train]).isdisjoint(panel["block"][test])
    model,seq,ev=train_loco(panel,train,fold)
    with threadpool_limits(limits=4):
        evaluate_spatial(panel,train,test,seq,ev,model,fold)


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--fold",type=int,choices=[0,1],default=0)
    main(parser.parse_args().fold)
