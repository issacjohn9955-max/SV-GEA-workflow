"""Evaluate cross-fitted LD features and donor ensembling on locked calls."""
import hashlib

import numpy as np
import pandas as pd
import torch
from scipy.optimize import minimize_scalar
from scipy.special import softmax

from scaling.evaluate import cross_entropy,infer,replay
from scaling.train import split_digest
from src.common import CFG, MECHANISMS, PRIVATE, digest, log, write_json
from src.evaluation.benchmark import (TARGETS, aggregate_units,bootstrap_counts,curve,fit_temperature,
                                      intervals,metric_dosage,metric_row,metrics,sums)
from .ld import LdEncoder
from .train import ROOT,SPEC,fixed_batches,inputs,score

R=ROOT/"results"


def probabilities(logits, truth):
    t=fit_temperature(logits,truth)
    return softmax(logits/t,axis=1),t


def donor_gate(p):
    return np.digitize(p.max(1), [.60,.80,.95])


def gated_blend(donor_val,transformer_val,donor_test,transformer_test,truth):
    """Validation-only convex mixing, with 4 predeclared confidence strata."""
    def fit(p,q):
        return float(minimize_scalar(lambda a:-np.log(((1-a)*p+a*q).clip(1e-12)).mean(),
                                     bounds=(0.,1.),method="bounded").x)
    p=donor_val[np.arange(len(truth)),truth]
    q=transformer_val[np.arange(len(truth)),truth]
    global_weight=fit(p,q)
    va,te=donor_gate(donor_val),donor_gate(donor_test)
    weights=[]
    for i in range(4):
        use=va==i
        weights.append(fit(p[use],q[use]) if use.sum()>=200 else global_weight)
    a=np.asarray(weights)
    def apply(b,t,j):
        w=a[j,None]
        return ((1-w)*b+w*t).astype(np.float32)
    return apply(donor_val,transformer_val,va),apply(donor_test,transformer_test,te),weights


def ld_only(seq,ev,samples,rows):
    base=np.zeros((len(rows),3),dtype=np.float32)
    signal=np.zeros_like(base)
    supporting=np.zeros(len(rows),dtype=np.int8)
    for window,x,target in fixed_batches(seq,samples,rows):
        for first in range(0,len(samples),32):
            sl=slice(first,first+32)
            valid=target[sl]>=0
            idx=target[sl][valid]
            _,meta=ev.tensors(samples[sl],np.full(len(samples[sl]),window),x[sl],False)
            base[idx]=meta["prior"][valid].numpy()
            signal[idx]=meta["ld"].sum(2)[valid].numpy()
            supporting[idx]=meta["ld"].ne(0).any(-1).sum(-1)[valid].numpy()
    return base,signal,supporting


def calibrate_and_write(panel, rows, valid_rows, candidates, hybrid_meta):
    ids,boot=bootstrap_counts(rows,panel,np.random.default_rng(CFG["seed"]+55))
    history, points, deltas, masked, intervals_out=[],[],[],[],[]
    booted={}
    low_mask=rows[:,3]
    threshold_grids=[]
    for name,(val,test) in candidates.items():
        vp,t=probabilities(val,valid_rows[:,3])
        tp=softmax(test/t,axis=1)
        _,cv,nv,fv=sums(valid_rows,vp)
        vx=curve(cv,nv,fv,name)
        z,correct,nr,confidence=sums(rows,tp)
        row=metric_row(z.sum(0))
        loci,idx=np.unique(rows[:,1],return_inverse=True)
        r2=metric_dosage(aggregate_units(z[:,:15],idx,len(loci)))
        history.append(dict(model=name,temperature=t,validation_ce=cross_entropy(val,valid_rows[:,3]),
                            validation_calibrated_ce=cross_entropy(val/t,valid_rows[:,3]),
                            test_ce=cross_entropy(test,low_mask),test_calibrated_ce=cross_entropy(test/t,low_mask),
                            site_dosage_r2=float(np.nanmean(r2)),**row))
        curv=curve(correct,nr,confidence,name)
        threshold_grids.append(curv)
        booted[name]=metrics(boot @ aggregate_units(z,ids,boot.shape[1]))
        intervals_out.extend(intervals(name,booted[name]))
        for key,(target_acc,target_nrc) in TARGETS.items():
            eligible=vx[(vx.accuracy>=target_acc)&(vx.nrc>=target_nrc)&(vx.accepted>=200)&(vx.accepted_nonref_union>=30)]
            cut=None if eligible.empty else float(eligible.iloc[0].threshold)
            ok=np.zeros(len(rows),dtype=bool) if cut is None else confidence>=cut
            selected=metric_row(z[ok].sum(0)) if ok.any() else {"accuracy":np.nan,"nrc":np.nan}
            points.append(dict(model=name,target=key,threshold=cut,coverage=ok.mean(),accepted=int(ok.sum()),
                               accuracy=selected["accuracy"],nrc=selected["nrc"],
                               meets_target=bool(selected["accuracy"]>=target_acc and selected["nrc"]>=target_nrc)))
        for i,mechanism in enumerate(MECHANISMS):
            masked.append(dict(model=name,mechanism=mechanism,**metric_row(z[rows[:,2]==i].sum(0))))
        log(f"{name}: validation calibrated CE {history[-1]['validation_calibrated_ce']:.5f}, test {row['accuracy']:.4%}, NRC {row['nrc']:.4%}")
    frame=pd.DataFrame(history).set_index("model")
    for model,ref in (("LD_small","T256_previous"),("LD_large","T256_previous"),("LD_large","LD_small"),
                      ("LD_small","Donor"),("LD_large","Donor"),("Hybrid_small","Donor"),("Hybrid_large","Donor"),
                      ("LD_pair_only","Donor")):
        for key in ("accuracy","nrc","brier","macro_f1"):
            delta=booted[model][key]-booted[ref][key]
            lower,upper=np.nanquantile(delta,[.025,.975])
            deltas.append(dict(model=model,reference=ref,metric=key,delta=frame.loc[model,key]-frame.loc[ref,key],
                               lower=lower,upper=upper))
    chosen=min(("Hybrid_small","Hybrid_large"),key=lambda x:frame.loc[x,"validation_calibrated_ce"])
    frame.to_csv(R/"metrics.tsv",sep="\t")
    pd.DataFrame(points).to_csv(R/"operating_points.tsv",sep="\t",index=False)
    pd.DataFrame(deltas).to_csv(R/"paired_deltas.tsv",sep="\t",index=False)
    pd.DataFrame(masked).to_csv(R/"by_mechanism.tsv",sep="\t",index=False)
    pd.DataFrame(intervals_out).to_csv(R/"bootstrap.tsv",sep="\t",index=False)
    pd.concat(threshold_grids).to_csv(R/"coverage_curves.tsv",sep="\t",index=False)
    write_json(R/"audit.json",dict(test_masks=len(rows),validation_masks=len(valid_rows),hybrid_fit=hybrid_meta,
               chosen_hybrid=chosen,chosen_by="minimum calibrated validation cross-entropy",
               test_rows_sha256=hashlib.sha256(rows.tobytes()).hexdigest(),
               validation_rows_sha256=hashlib.sha256(valid_rows.tobytes()).hexdigest(),
               frozen_panel_sha256=digest(PRIVATE/"panel.npz")))


def main():
    torch.set_num_threads(16)
    torch.set_num_interop_threads(1)
    ctx=replay()
    panel,_,valid,test,_,_,rows,valid_rows=ctx
    seq,ev,train,v,t,shared=inputs(panel)
    np.testing.assert_array_equal(shared,valid_rows)
    np.testing.assert_array_equal(v,valid)
    np.testing.assert_array_equal(t,test)
    old_v,donor_v,old_t,donor_t=infer("large",ctx)
    donor_v_p,tv=probabilities(donor_v,valid_rows[:,3])
    donor_t_p=softmax(donor_t/tv,axis=1)
    candidates={"T256_previous":(old_v,old_t),"Donor":(donor_v,donor_t)}
    base,pair,_=ld_only(seq,ev,valid,valid_rows)
    coef=float(minimize_scalar(lambda w:cross_entropy(base+w*pair,valid_rows[:,3]),bounds=(0.,1.5),method="bounded").x)
    z,tz,support=ld_only(seq,ev,test,rows)
    pd.DataFrame([
        dict(mechanism=m,n=int((rows[:,2]==i).sum()),fraction_with_ld=float((support[rows[:,2]==i]>0).mean()),
             median_observed_ld_neighbors=float(np.median(support[rows[:,2]==i])))
        for i,m in enumerate(MECHANISMS)
    ]).to_csv(R/"ld_support.tsv",sep="\t",index=False)
    candidates["LD_pair_only"]=(base+coef*pair,z+coef*tz)
    hybrid_meta={"LD_pair_weight":coef}
    for scale in ("small","large"):
        cp=torch.load(ROOT/"checkpoints"/f"{scale}_best.pt",weights_only=True,map_location="cpu")
        assert cp["spec"]==SPEC and cp["split_sha"]==split_digest(train,valid,test)
        assert cp["data_sha"]==digest(PRIVATE/"panel.npz")
        model=LdEncoder(cp["cfg"],SPEC)
        model.load_state_dict(cp["state"])
        pred_v=score(model,seq,ev,valid,valid_rows,SPEC["batch"])
        pred_t=score(model,seq,ev,test,rows,SPEC["batch"])
        candidates["LD_"+scale]=(pred_v,pred_t)
        pv,temp=probabilities(pred_v,valid_rows[:,3])
        pt=softmax(pred_t/temp,axis=1)
        a,b,w=gated_blend(donor_v_p,pv,donor_t_p,pt,valid_rows[:,3])
        candidates["Hybrid_"+scale]=(np.log(a.clip(1e-12)),np.log(b.clip(1e-12)))
        hybrid_meta[scale]=w
        log(f"Completed shared validation and test inference for {scale}, gate weights={np.round(w,3)}")
    calibrate_and_write(panel,rows,valid_rows,candidates,hybrid_meta)


if __name__=="__main__":
    main()
