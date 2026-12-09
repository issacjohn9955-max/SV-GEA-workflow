"""Spatial fold 2 imputation replication with separately fitted LD/evidence."""
import time

import numpy as np
import pandas as pd
import torch
from torch.nn import functional as F
from scipy.special import softmax
from threadpoolctl import threadpool_limits

from optimize.evaluate import probabilities,gated_blend
from optimize.ld import Evidence,LdEncoder
from optimize.train import fixed_batches,score
from scaling.evaluate import cross_entropy
from scaling.train import sequence,split_digest
from src.common import CFG,MECHANISMS,PRIVATE,digest,load_panel,log,write_json
from src.evaluation.benchmark import (TARGETS,aggregate_units,bootstrap_counts,curve,donor_probabilities,metric_row,metrics,sums)
from src.training.train import save,split_indices
from .settings import ROOT,SPEC

RESULTS=ROOT/"results"
SEED=SPEC["seed"]+1201
EPOCHS=4
STEPS=180
MECH=(1,3)


def rows_for(seq,ids,seed):
    output=[]
    rng=np.random.default_rng(seed)
    for m in MECH:
        for w,sites in enumerate(seq.windows):
            _,gt,mask=seq.get(ids,np.full(len(ids),w),m,rng)
            a,b=np.nonzero(mask)
            output.append(np.column_stack((ids[a],sites[b],np.full(len(a),m),gt[a,b])))
    return np.concatenate(output)


def fit(panel,seq,ev,train,valid,test,vrows,split):
    torch.manual_seed(SEED)
    r=np.random.default_rng(SEED)
    model=LdEncoder(CFG|SPEC["sizes"]["small"],SPEC)
    path=ROOT/"checkpoints/spatial_fold2_best.pt"
    resume=ROOT/"checkpoints/spatial_fold2_last.pt"
    sha=digest(PRIVATE/"panel.npz")
    opt=torch.optim.AdamW(model.parameters(),lr=.001,weight_decay=.01)
    history=[]
    best=float("inf")
    best_epoch=0
    if resume.exists():
        state=torch.load(resume,weights_only=True)
        assert (state["panel"],state["split"],state["spec"])==(sha,split,SPEC)
        model.load_state_dict(state["state"])
        opt.load_state_dict(state["optimizer"])
        r.bit_generator.state=state["rng"]
        torch.random.set_rng_state(state["torch_rng"])
        history,best,best_epoch=state["history"],state["best"],state["best_epoch"]
        if best_epoch==len(history):
            save(path,{k:state[k] for k in ("state","panel","split","spec","best_epoch")})
    # Same frozen validation mosaic at every epoch; all pairs remain masked.
    order=np.random.default_rng(SEED+4).choice(len(vrows),min(15000,len(vrows)),replace=False)
    for epoch in range(len(history)+1,EPOCHS+1):
        tick=time.monotonic()
        model.train()
        for u in range(STEPS):
            step=(epoch-1)*STEPS+u
            opt.param_groups[0]["lr"]=.001*min(1,(step+1)/90)*(1-.75*step/(EPOCHS*STEPS))
            s=r.choice(train,SPEC["batch"])
            w=r.integers(len(seq.windows),size=len(s))
            x,y,mask=seq.get(s,w,r.integers(len(MECHANISMS),size=len(s)),r)
            xt,meta=ev.tensors(s,w,x,True)
            loss=F.cross_entropy(model(xt,meta)[mask],torch.as_tensor(y[mask],dtype=torch.long))
            opt.zero_grad(set_to_none=True)
            loss.backward()
            torch.nn.utils.clip_grad_norm_(model.parameters(),1.,error_if_nonfinite=True)
            opt.step()
        val=cross_entropy(score(model,seq,ev,valid,vrows,SPEC["batch"],order),vrows[order,3])
        if val<best:
            best,best_epoch=val,epoch
        history.append(dict(epoch=epoch,steps=epoch*STEPS,validation_ce=val,seconds=time.monotonic()-tick,best_epoch=best_epoch))
        state=dict(state=model.state_dict(),optimizer=opt.state_dict(),panel=sha,split=split,spec=SPEC,
                   best=best,best_epoch=best_epoch,history=history,rng=r.bit_generator.state,torch_rng=torch.random.get_rng_state())
        save(resume,state)
        if best_epoch==epoch:
            save(path,{k:state[k] for k in ("state","panel","split","spec","best_epoch")})
        log(f"Fold2 spatial fill, epoch {epoch}/{EPOCHS}, validation CE={val:.5f}")
    pd.DataFrame(history).to_csv(ROOT/"logs/spatial_training.tsv",sep="\t",index=False)
    model.load_state_dict(torch.load(path,weights_only=True)["state"])
    return model


def donor(seq,panel,subjects,rows):
    out=np.full((len(rows),3),np.nan,dtype=np.float32)
    for w,x,targets in fixed_batches(seq,subjects,rows):
        a,b=np.nonzero(targets>=0)
        if not len(a):
            continue
        index=seq.windows[w]
        index=index[index>=0]
        with threadpool_limits(limits=4,user_api="blas"):
            prob=donor_probabilities(x[:,:len(index)],seq.g[seq.training,w,:len(index)],
                                    seq.prior[index],panel["bp"][index])
        out[targets[a,b]]=np.log(prob[a,b].clip(1e-12))
    assert np.isfinite(out).all()
    return out


def run():
    torch.set_num_threads(12)
    torch.set_num_interop_threads(1)
    panel=load_panel()
    train,valid,test=split_indices(panel,"fold2")
    assert set(panel["block"][np.r_[train,valid]]).isdisjoint(panel["block"][test])
    assert set(panel["component"][np.r_[train,valid]]).isdisjoint(panel["component"][test])
    split=split_digest(train,valid,test)
    seq=sequence(panel,train,SPEC["context"])
    ev=Evidence(seq,train,panel["component"],SPEC)
    windows=sequence(panel,train,64)
    vrows=rows_for(windows,valid,SEED+10)
    model=fit(panel,seq,ev,train,valid,test,vrows,split)
    rows=rows_for(windows,test,SEED+20)
    bv,btest=donor(seq,panel,valid,vrows),donor(seq,panel,test,rows)
    nv,ntest=score(model,seq,ev,valid,vrows,32),score(model,seq,ev,test,rows,32)
    pv,tb=probabilities(bv,vrows[:,3])
    nt,tmod=probabilities(nv,vrows[:,3])
    hv,ht,w=gated_blend(pv,nt,softmax(btest/tb,axis=1),softmax(ntest/tmod,axis=1),vrows[:,3])
    runs={"Donor":(bv,btest),"LD16":(nv,ntest),
          "Hybrid":(np.log(hv.clip(1e-12)),np.log(ht.clip(1e-12)))}
    results,coverage,stats=[],[],{}
    idx,boot=bootstrap_counts(rows,panel,np.random.default_rng(SEED+5))
    for name,(a,b) in runs.items():
        a,temp=probabilities(a,vrows[:,3])
        b=softmax(b/temp,axis=1)
        x,ct,nt,q=sums(rows,b)
        _,cv,nv,pv=sums(vrows,a)
        grid=curve(cv,nv,pv,name)
        stats[name]=metrics(boot@aggregate_units(x,idx,boot.shape[1]))
        for tag,(acc,nrc) in TARGETS.items():
            keep=grid[(grid.accuracy>=acc)&(grid.nrc>=nrc)&(grid.accepted>=200)&(grid.accepted_nonref_union>=30)]
            mask=np.zeros(len(x),dtype=bool) if keep.empty else q>=float(keep.iloc[0].threshold)
            selected=metric_row(x[mask].sum(0)) if mask.any() else {"accuracy":np.nan,"nrc":np.nan}
            coverage.append(dict(model=name,target=tag,coverage=float(mask.mean()),
                                 test_accuracy=selected["accuracy"],test_nrc=selected["nrc"]))
        results.append(dict(model=name,**metric_row(x.sum(0))))
    score_rows=pd.DataFrame(results).set_index("model")
    contrast=[]
    for name in ("LD16","Hybrid"):
        for metric in ("accuracy","nrc"):
            lo,hi=np.nanquantile(stats[name][metric]-stats["Donor"][metric],[.025,.975])
            contrast.append(dict(model=name,metric=metric,delta=score_rows.loc[name,metric]-score_rows.loc["Donor",metric],low=lo,high=hi))
    score_rows.to_csv(RESULTS/"spatial_fill_metrics.tsv",sep="\t")
    pd.DataFrame(coverage).to_csv(RESULTS/"spatial_fill_thresholds.tsv",sep="\t",index=False)
    pd.DataFrame(contrast).to_csv(RESULTS/"spatial_fill_deltas.tsv",sep="\t",index=False)
    write_json(RESULTS/"spatial_fill_audit.json",dict(fold=2,birds_test=len(test),train=len(train),validation=len(valid),
         blocks_test=len(set(panel["block"][test])),test_masks=len(rows),validation_masks=len(vrows),
         mechanisms=[MECHANISMS[i] for i in MECH],gate_weights=w,split_digest=split))
    log(f"Fold2 spatial fill complete, {len(rows):,} shared masks")


if __name__=="__main__":
    run()
