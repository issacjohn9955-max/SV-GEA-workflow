"""Budget grid and locked inference, with matched donor and prior LD workflow."""
import argparse
import os

import numpy as np
import pandas as pd
import torch
from scipy.special import softmax
from threadpoolctl import threadpool_limits

from optimize import train as prior
from optimize.evaluate import gated_blend,probabilities
from optimize.ld import Evidence,LdEncoder
from optimize.train import score
from scaling.evaluate import cross_entropy,infer,replay
from scaling.train import split_digest
from src.common import CFG,MECHANISMS,PRIVATE,digest,log,write_json
from src.evaluation.benchmark import TARGETS,aggregate_units,bootstrap_counts,curve,metric_row,metrics,sums
from .train import ROOT,SPEC,prepare

R=ROOT/"results"


def open_model(path,spec):
    ck=torch.load(path,map_location="cpu",weights_only=True)
    cfg=ck["cfg"] if "cfg" in ck else ck["config"]
    model=LdEncoder(cfg,spec)
    model.load_state_dict(ck["state"])
    return model,ck


def report_metrics(panel,rows,vrows,inputs):
    summary,thresholds,strata=[],[],[]
    truth=rows[:,3]
    vtruth=vrows[:,3]
    test_idx,boot=bootstrap_counts(rows,panel,np.random.default_rng(CFG["seed"]+55))
    shapes={}
    for name,(v,z) in inputs.items():
        pv,temp=probabilities(v,vtruth)
        pt=softmax(z/temp,axis=1)
        te,correct,nonref,conf=sums(rows,pt)
        _,vc,vn,vf=sums(vrows,pv)
        vc_grid=curve(vc,vn,vf,name)
        out=metric_row(te.sum(0))
        picked=np.log(pt[np.arange(len(pt)),truth].clip(1e-20))
        raw=boot @ aggregate_units(np.column_stack((te,-picked)),test_idx,boot.shape[1])
        stats=metrics(raw[:,:45])
        stats["test_calibrated_ce"]=raw[:,45]/stats["n"]
        shapes[name]=stats
        summary.append(dict(model=name,temp=temp,validation_ce=cross_entropy(v,vtruth),
                 validation_calibrated_ce=cross_entropy(v/temp,vtruth),test_ce=cross_entropy(z,truth),
                 test_calibrated_ce=-float(picked.mean()),**out))
        for label,(acc,nrc) in TARGETS.items():
            ok=vc_grid[(vc_grid.accuracy>=acc)&(vc_grid.nrc>=nrc)&(vc_grid.accepted>=200)&(vc_grid.accepted_nonref_union>=30)]
            rule=None if ok.empty else float(ok.iloc[0].threshold)
            accept=np.zeros(len(te),dtype=bool) if rule is None else conf>=rule
            sc=metric_row(te[accept].sum(0)) if accept.any() else {"accuracy":np.nan,"nrc":np.nan}
            thresholds.append(dict(model=name,target=label,threshold=rule,accepted=int(accept.sum()),
                coverage=float(accept.mean()),accuracy=sc["accuracy"],nrc=sc["nrc"],
                test_passed=bool(sc["accuracy"]>=acc and sc["nrc"]>=nrc)))
        for i,k in enumerate(MECHANISMS):
            strata.append(dict(model=name,mechanism=k,**metric_row(te[rows[:,2]==i].sum(0))))
        log(f"{name}: concordance {out['accuracy']:.4%}, validation CE {summary[-1]['validation_calibrated_ce']:.5f}")
    table=pd.DataFrame(summary).set_index("model")
    selected_hybrid=min((name for name in inputs if name.startswith("Hybrid_")),key=lambda k:table.loc[k,"validation_calibrated_ce"])
    spec=[("large","small"),("wide","large"),("wide","small"),(selected_hybrid,"Donor"),
          (selected_hybrid,"Prior_hybrid"),("Prior_hybrid","Donor")]
    paired=[]
    for a,b in spec:
        for k in ("accuracy","nrc","test_calibrated_ce"):
            low,high=np.nanquantile(shapes[a][k]-shapes[b][k],[.025,.975])
            paired.append(dict(model=a,reference=b,metric=k,delta=table.loc[a,k]-table.loc[b,k],low=low,high=high))
    table.to_csv(R/"test_metrics.tsv",sep="\t")
    pd.DataFrame(thresholds).to_csv(R/"operating_points.tsv",sep="\t",index=False)
    pd.DataFrame(strata).to_csv(R/"mask_metrics.tsv",sep="\t",index=False)
    pd.DataFrame(paired).to_csv(R/"paired_deltas.tsv",sep="\t",index=False)
    return selected_hybrid


def mixture(donor, other, truth):
    pv,tb=probabilities(donor[0],truth)
    pt=softmax(donor[1]/tb,axis=1)
    mv,mt=probabilities(other[0],truth)
    v,t,w=gated_blend(pv,mv,pt,softmax(other[1]/mt,axis=1),truth)
    return (np.log(v.clip(1e-12)),np.log(t.clip(1e-12))),w


def cached_score(path,kind,model,seq,ev,subjects,rows,panel_hash):
    name=ROOT/"private"/f"{path.stem}_{kind}.npz"
    import hashlib
    key=digest(path)+panel_hash+hashlib.sha256(rows.tobytes()).hexdigest()
    if name.exists():
        with np.load(name,allow_pickle=False) as f:
            if str(f["key"])==key:
                return f["values"]
    z=score(model,seq,ev,subjects,rows,SPEC["batch"])
    temp=name.with_name(f"{name.stem}.{os.getpid()}.tmp.npz")
    np.savez(temp,key=key,values=z)
    temp.replace(name)
    return z


def main(stage="all"):
    torch.set_num_threads(12)
    torch.set_num_interop_threads(1)
    ctx=replay()
    panel,_,valid,test,_,_,rows,vrows=ctx
    seq,ev,train,_,_,share=prepare(panel)
    np.testing.assert_array_equal(share,vrows)
    y=vrows[:,3]
    splitsha=split_digest(train,valid,test)
    sha=digest(PRIVATE/"panel.npz")
    test_inputs={}
    if stage=="all":
        with threadpool_limits(limits=4,user_api="blas"):
            _,vd,_,td=infer("large",ctx)
        donor=(vd,td)
        test_inputs["Donor"]=donor
    budget_results=[]
    gates={}
    for width in (SPEC["sizes"] if stage=="all" else [stage]):
        for epoch in (3,6,9):
            path=ROOT/"checkpoints"/f"{width}_budget{epoch}.pt"
            m,c=open_model(path,SPEC)
            if c["split_sha"]!=splitsha or c["panel_sha"]!=sha or c["spec"]!=SPEC:
                raise ValueError(path)
            z=cached_score(path,"valid",m,seq,ev,valid,vrows,sha)
            _,temp=probabilities(z,y)
            v=z.argmax(1)
            nonref=(v>0)|(y>0)
            budget_results.append(dict(size=width,updates=epoch*SPEC["steps"],
               parameters=sum(p.numel() for p in m.parameters()),best_epoch=c["best_epoch"],
               validation_ce=cross_entropy(z,y),validation_calibrated_ce=cross_entropy(z/temp,y),
               validation_accuracy=float((v==y).mean()),validation_nrc=float((v[nonref]==y[nonref]).mean())))
            if stage=="all":
                pd.DataFrame(budget_results).to_csv(R/"budget_grid.tsv",sep="\t",index=False)
            log(f"{width} budget {epoch*SPEC['steps']} validation CE={budget_results[-1]['validation_ce']:.5f}")
            if epoch==9:
                zt=cached_score(path,"test",m,seq,ev,test,rows,sha)
                if stage=="all":
                    test_inputs[width]=(z,zt)
                    test_inputs["Hybrid_"+width],gates[width]=mixture(donor,(z,zt),y)
    if stage!="all":
        return
    incumbent,old=open_model(prior.ROOT/"checkpoints/large_best.pt",prior.SPEC)
    if old["split_sha"]!=splitsha or old["data_sha"]!=sha:
        raise ValueError("Prior optimized checkpoint split mismatch")
    evidence=Evidence(seq,train,panel["component"],prior.SPEC)
    old_v=score(incumbent,seq,evidence,valid,vrows,prior.SPEC["batch"])
    old_t=score(incumbent,seq,evidence,test,rows,prior.SPEC["batch"])
    test_inputs["Prior_LD8"]=(old_v,old_t)
    test_inputs["Prior_hybrid"],gates["prior"]=mixture(donor,(old_v,old_t),y)
    chosen=report_metrics(panel,rows,vrows,test_inputs)
    write_json(R/"evaluation_audit.json",dict(test_masks=len(rows),val_masks=len(vrows),primary_hybrid=chosen,
         chosen_by="calibrated validation loss",gate_weights=gates,budget_epochs=[3,6,9],device="cpu"))
    log("Finished scaling and held-out comparisons")


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--device",choices=["cpu"],default="cpu")
    p.add_argument("--stage",choices=["all",*SPEC["sizes"]],default="all")
    a=p.parse_args()
    main(a.stage)
