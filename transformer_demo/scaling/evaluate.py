"""Replay v0.1 masks and compare both scaled encoders on exactly the same calls."""
import argparse
import os
import hashlib

import numpy as np
import pandas as pd
import torch
from scipy.special import logsumexp, softmax
from threadpoolctl import threadpool_limits

from src.common import CFG, CHECKPOINTS, MASK, MECHANISMS, NA, PRIVATE, digest, load_panel, log, write_json
from src.evaluation.benchmark import (
    TARGETS, aggregate_units, bootstrap_counts, curve, donor_probabilities, fit_temperature,
    intervals, metric_dosage, metric_row, metrics, stratifications, sums,
)
from src.models.encoder import Encoder
from .train import ROOT, SCALES, config, partitions, sequence, split_digest

RESULTS = ROOT / "results"


def validation_rows(old, old_valid, common_valid):
    """Regenerate masks using the exact original generator and complete cohort order."""
    rng = np.random.default_rng(CFG["seed"] + 201)
    common = np.isin(old_valid, common_valid)
    rows = []
    for mech in range(len(MECHANISMS)):
        for k,window in enumerate(old.windows):
            _, truth, held = old.get(old_valid,np.full(len(old_valid),k),mech,rng)
            i,j = np.nonzero(held & common[:,None])
            rows.append(np.column_stack((old_valid[i],window[j],np.full(len(i),mech),truth[i,j])))
    return np.concatenate(rows)


def evidence_rows(archive, gt, expected):
    rows = np.column_stack([archive[k] for k in ("sample","site","mechanism","truth")])
    np.testing.assert_array_equal(np.unique(rows[:,0]), expected)
    np.testing.assert_array_equal(rows[:,3], gt[rows[:,0],rows[:,1]])
    assert np.all(rows[:,3] < NA)
    assert len(np.unique(rows[:,:3],axis=0)) == len(rows)
    return rows


def predictions(model, seq, panel, samples, rows, batch):
    out = {name:np.full((len(rows),3),np.nan,dtype="f") for name in ("transformer", "donor")}
    sample_index = np.full(len(seq.gt),-1)
    sample_index[samples] = np.arange(len(samples))
    for mech in range(len(MECHANISMS)):
        group = np.flatnonzero(rows[:,2] == mech)
        call_index = np.full((len(samples),seq.gt.shape[1]),-1,dtype=np.int32)
        call_index[sample_index[rows[group,0]],rows[group,1]] = group
        for i,window in enumerate(seq.windows):
            n = int((window>=0).sum())
            coordinates = window[:n]
            table = call_index[:,coordinates]
            a,b = np.nonzero(table>=0)
            x = seq.g[samples,i].copy()
            x[a,b] = MASK
            index = table[a,b]
            ws = np.full(len(samples),i)
            with threadpool_limits(limits=4, user_api="blas"):
                p = donor_probabilities(x[:,:n],seq.g[seq.training,i,:n],seq.prior[coordinates],panel["bp"][coordinates])
            out["donor"][index] = np.log(p[a,b].clip(1e-12))
            scores = []
            with torch.inference_mode():
                for start in range(0,len(x),batch):
                    sl = slice(start,start+batch)
                    xt,meta = seq.tensors(x[sl],ws[sl],"cpu")
                    scores.append(model(xt,meta)[0].numpy())
            out["transformer"][index] = np.concatenate(scores)[a,b]
        log(f"Scored {len(samples)} samples, {seq.windows.shape[1]}-SV windows, {MECHANISMS[mech]}")
    assert all(np.isfinite(value).all() for value in out.values())
    return out


def opened(scale, device="cpu"):
    if scale=="baseline":
        state=torch.load(CHECKPOINTS/"main_T1_best.pt",weights_only=True,map_location=device)
        return Encoder(CFG).eval(),state
    cfg = config(scale)
    state=torch.load(ROOT/"checkpoints"/f"{scale}_best.pt",weights_only=True,map_location=device)
    assert cfg==state["config"]
    return Encoder(cfg).eval(),state


def cross_entropy(logits, truth):
    z = np.asarray(logits,dtype="d")
    return float((logsumexp(z,axis=1)-z[np.arange(len(z)),truth]).mean())


def summarize(rows, val_rows, data, vals, panel, original):
    scores, thresholds, cis, strata, curves, comparison = [], [], [], [], [], []
    boot_idx, boot = bootstrap_counts(rows,panel,np.random.default_rng(CFG["seed"]+55))
    regions = stratifications(rows,panel,original.training,original)
    partitions = [(key,str(value),vector==value) for key,vector in regions.items() for value in np.unique(vector)]
    by_model = {}
    private = {key: rows[:,i] for i,key in enumerate(("sample","site","mechanism","truth"))}
    for name, x in data.items():
        v = vals[name]
        temperature = fit_temperature(v,val_rows[:,3])
        vp, tp = softmax(v/temperature,axis=1),softmax(x/temperature,axis=1)
        private[name] = tp.astype("f")
        _,cv,nv,fv = sums(val_rows,vp)
        grid = curve(cv,nv,fv,name)
        ts,ct,nt,ft = sums(rows,tp)
        summary = metric_row(ts.sum(0))
        loci, index = np.unique(rows[:,1],return_inverse=True)
        moments = aggregate_units(ts[:,:15],index,len(loci))
        r2 = metric_dosage(moments)
        defined = np.isfinite(r2)&(moments[:,:9].sum(1)>=8)
        scores.append(dict(model=name,temperature=temperature,validation_masks=len(v),test_masks=len(x),
                           validation_ce=cross_entropy(v,val_rows[:,3]),test_ce=cross_entropy(x,rows[:,3]),
                           test_calibrated_ce=cross_entropy(x/temperature,rows[:,3]),
                           dosage_r2_site_mean=r2[defined].mean() if defined.any() else np.nan,
                           dosage_r2_site_n=int(defined.sum()),**summary))
        test_curve = curve(ct,nt,ft,name)
        curves.append(test_curve)
        boot_stats = metrics(boot @ aggregate_units(ts,boot_idx,boot.shape[1]))
        by_model[name] = boot_stats
        cis.extend(intervals(name,boot_stats))
        for target,(a,b) in TARGETS.items():
            possible = grid[(grid.accuracy>=a)&(grid.nrc>=b)&(grid.accepted>=200)&(grid.accepted_nonref_union>=30)]
            rule = None if possible.empty else possible.iloc[0]
            use = np.zeros(len(x),dtype=bool) if rule is None else ft>=rule.threshold
            s = metric_row(ts[use].sum(0)) if use.any() else {"accuracy":np.nan,"nrc":np.nan}
            select_boot = metrics(boot @ aggregate_units(ts[use],boot_idx[use],boot.shape[1]))
            select_boot["coverage"] = select_boot["n"]/boot_stats["n"]
            cis.extend(intervals(f"{name}_{target}",select_boot))
            thresholds.append(dict(model=name,target=target,threshold=rule.threshold if rule is not None else np.nan,
                                   validation_coverage=rule.coverage if rule is not None else 0.,
                                   test_coverage=use.mean(),test_accepted=int(use.sum()),test_accuracy=s["accuracy"],
                                   test_nrc=s["nrc"],meets_test_targets=bool(s["accuracy"]>=a and s["nrc"]>=b)))
        for dimension, level, use in partitions:
            if use.sum()>=100 and len(np.unique(rows[use,0]))>=5:
                strata.append(dict(model=name,dimension=dimension,level=level,**metric_row(ts[use].sum(0))))
        log(f"{name}: validation CE={scores[-1]['validation_ce']:.5f}, test accuracy={summary['accuracy']:.4f}, NRC={summary['nrc']:.4f}")
    totals = pd.DataFrame(scores).set_index("model")
    for left,right in (("T_medium","T_v01"),("T_large","T_medium"),("T_large","T_v01"),
                       ("T_v01","B1_v01"),("T_medium","B1_medium"),("T_large","B1_large"),("T_large","B1_v01")):
        for metric in ("accuracy","nrc","macro_f1","brier"):
            diff=by_model[left][metric]-by_model[right][metric]
            low,high=np.nanquantile(diff,[.025,.975])
            comparison.append(dict(model=left,reference=right,metric=metric,delta=totals.loc[left,metric]-totals.loc[right,metric],lo=low,hi=high))
    pd.DataFrame(scores).to_csv(RESULTS/"metrics.tsv",sep="\t",index=False)
    pd.DataFrame(thresholds).to_csv(RESULTS/"thresholds.tsv",sep="\t",index=False)
    pd.DataFrame(cis).to_csv(RESULTS/"bootstrap.tsv",sep="\t",index=False)
    pd.DataFrame(comparison).to_csv(RESULTS/"paired_deltas.tsv",sep="\t",index=False)
    pd.DataFrame(strata).to_csv(RESULTS/"strata.tsv",sep="\t",index=False)
    pd.concat(curves).to_csv(RESULTS/"curves.tsv",sep="\t",index=False)
    tmp=ROOT/"private"/"predictions.tmp.npz"
    np.savez_compressed(tmp,**private)
    tmp.replace(ROOT/"private"/"predictions.npz")


def replay():
    panel = load_panel()
    splits,valid,test = partitions(panel)
    original = sequence(panel,splits["baseline"],CFG["context"])
    np.testing.assert_array_equal(original.windows,panel["windows"])
    archive = np.load(PRIVATE/"main_predictions.npz",allow_pickle=False)
    rows = evidence_rows(archive,panel["gt"],test)
    val_rows = validation_rows(original,np.flatnonzero(panel["split"]=="valid"),valid)
    return panel, splits, valid, test, original, archive, rows, val_rows


def cache_key(scale, train, valid, test, rows, val_rows):
    checkpoint = (CHECKPOINTS/"main_T1_best.pt" if scale=="baseline"
                  else ROOT/"checkpoints"/f"{scale}_best.pt")
    hashes = [digest(checkpoint),digest(PRIVATE/"panel.npz"),split_digest(train,valid,test),
              hashlib.sha256(rows.tobytes()).hexdigest(),hashlib.sha256(val_rows.tobytes()).hexdigest()]
    if scale=="baseline":
        hashes.extend([digest(PRIVATE/"main_predictions.npz"),digest(ROOT.parent/"results/main_metrics.tsv")])
    return hashlib.sha256("".join(hashes).encode()).hexdigest()


def infer(scale, context):
    panel,splits,valid,test,original,archive,rows,val_rows = context
    training = splits[scale]
    key = cache_key(scale,training,valid,test,rows,val_rows)
    cache = ROOT/"private"/f"inference_{scale}.npz"
    if cache.exists():
        with np.load(cache,allow_pickle=False) as prev:
            if str(prev["key"])==key:
                log(f"Reusing validated {scale} predictions")
                return prev["t_valid"],prev["b_valid"],prev["t_test"],prev["b_test"]
    model, weights = opened(scale)
    model.load_state_dict(weights["state"])
    assert weights["panel_sha256"] == digest(PRIVATE/"panel.npz")
    if scale=="baseline":
        val = predictions(model,original,panel,valid,val_rows,96)
        published = pd.read_csv(ROOT.parent/"results/main_metrics.tsv",sep="\t").set_index("model")
        # Restore original logits up to a row constant before fitting the new common calibration.
        pred = {new:np.log(archive[old].clip(1e-20))*published.loc[old,"temperature"]
                for new,old in (("transformer","T1"),("donor","B1"))}
    else:
        assert weights["split_sha256"]==split_digest(training,valid,test)
        settings=config(scale)
        seq=sequence(panel,training,settings["context"])
        val=predictions(model,seq,panel,valid,val_rows,settings["batch"])
        pred=predictions(model,seq,panel,test,rows,settings["batch"])
    t_valid,b_valid,t_test,b_test = val["transformer"],val["donor"],pred["transformer"],pred["donor"]
    tmp = ROOT/"private"/f"inference_{scale}_{os.getpid()}.tmp.npz"
    np.savez(tmp,key=key,t_valid=t_valid,b_valid=b_valid,t_test=t_test,b_test=b_test)
    tmp.replace(cache)
    return t_valid,b_valid,t_test,b_test


def context_audit(context):
    """Quantify exactly how many observed neighbors each model could read."""
    panel,_,_,test,_,_,rows,_ = context
    g=panel["gt"][test]
    sample_idx=np.searchsorted(test,rows[:,0])
    output=[]
    for length in (64,128,256):
        from .train import make_windows
        windows=make_windows(panel["chrom"],length)
        slots=dict()
        spans=[]
        for k,w in enumerate(windows):
            selected=w[w>=0]
            slots.update((int(j),k) for j in selected)
            spans.append(int(np.ptp(panel["bp"][selected])))
        mapped=np.array([slots[int(i)] for i in rows[:,1]])
        observed = np.column_stack([(g[:,w[w>=0]]<NA).sum(1) for w in windows])
        for i,mech in enumerate(MECHANISMS):
            mask=rows[:,2]==i
            frequency=np.zeros_like(observed)
            np.add.at(frequency,(sample_idx[mask],mapped[mask]),1)
            observed_context=(observed-frequency)[sample_idx[mask],mapped[mask]]
            q1,median,q3=np.quantile(observed_context,[.25,.50,.75])
            output.append(dict(context=length,mechanism=mech,windows=len(windows),median_window_span_bp=np.median(spans),
                               target_masks=int(mask.sum()),visible_neighbours_q25=q1,
                               visible_neighbours_median=median,visible_neighbours_q75=q3))
    pd.DataFrame(output).to_csv(RESULTS/"context_audit.tsv",sep="\t",index=False)


def main(stage, threads):
    (ROOT/"private").mkdir(mode=0o700,exist_ok=True)
    RESULTS.mkdir(exist_ok=True)
    torch.set_num_threads(threads)
    torch.set_num_interop_threads(1)
    context = replay()
    panel,_,valid,test,original,_,rows,val_rows = context
    if stage in {"all","context"}:
        context_audit(context)
    if stage=="context":
        return
    if stage != "all":
        infer(stage,context)
        return
    data,vals = {},{}
    for scale in ("baseline",*SCALES):
        short = "v01" if scale=="baseline" else scale
        t_valid,b_valid,t_test,b_test = infer(scale,context)
        vals[f"T_{short}"],vals[f"B1_{short}"] = t_valid,b_valid
        data[f"T_{short}"],data[f"B1_{short}"] = t_test,b_test
    summarize(rows,val_rows,data,vals,panel,original)
    write_json(RESULTS/"evaluation_audit.json",dict(test_birds=len(test),validation_birds=len(valid),
        test_masks=len(rows), validation_masks=len(val_rows),mask_mechanisms=list(MECHANISMS),
        archived_predictions_sha256=digest(PRIVATE/"main_predictions.npz"),
        paired_test_mask_sha256=hashlib.sha256(rows.tobytes()).hexdigest(),
        validation_mask_sha256=hashlib.sha256(val_rows.tobytes()).hexdigest(),
        independent_of_training=True,shared_with_v01=True))
    log("Scaling evaluation complete")


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--stage",choices=["all","context","baseline",*SCALES],default="all")
    parser.add_argument("--threads",type=int,default=16)
    args=parser.parse_args()
    main(args.stage,args.threads)
