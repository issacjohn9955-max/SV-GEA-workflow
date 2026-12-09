"""Fixed-window and shared-mask training, with epoch-boundary recovery."""
import argparse
import json
import math
import resource
import time
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from torch.nn import functional as F

from scaling.evaluate import validation_rows
from scaling.train import partitions, sequence, split_digest
from src.common import CFG, MECHANISMS, MASK, PRIVATE, digest, load_panel, log, write_json
from src.training.train import save
from .ld import Evidence, LdEncoder

ROOT=Path(__file__).resolve().parent
SPEC=json.loads((ROOT/"configs/ld.json").read_text())


def inputs(panel):
    groups,valid,test=partitions(panel)
    train=groups["large"]
    seq=sequence(panel,train,SPEC["context"])
    original=sequence(panel,groups["baseline"],CFG["context"])
    rows=validation_rows(original,np.flatnonzero(panel["split"]=="valid"),valid)
    ev=Evidence(seq,train,panel["component"],SPEC)
    return seq,ev,train,valid,test,rows


def fixed_batches(seq,samples,rows):
    """Map exactly the same 64-SV reference masks into the wider windows."""
    ranks=np.full(len(seq.gt),-1)
    ranks[samples]=np.arange(len(samples))
    for m in range(len(MECHANISMS)):
        mask=np.flatnonzero(rows[:,2]==m)
        table=np.full((len(samples),seq.gt.shape[1]),-1,dtype=np.int32)
        table[ranks[rows[mask,0]],rows[mask,1]]=mask
        for w,site in enumerate(seq.windows):
            active=site[site>=0]
            x=seq.g[samples,w].copy()
            targets=np.full(x.shape,-1,dtype=np.int32)
            targets[:,:len(active)]=table[:,active]
            x[targets>=0]=MASK
            yield w,x,targets


def score(model,seq,ev,samples,rows,block,order=None):
    values=np.zeros((len(rows),3),dtype=np.float32)
    seen=np.zeros(len(rows),dtype=bool)
    validation_subset=None
    if order is not None:
        validation_subset=np.zeros(len(rows),dtype=bool)
        validation_subset[order]=True
    model.eval()
    with torch.inference_mode():
        for w,x,targets in fixed_batches(seq,samples,rows):
            use=targets>=0
            if validation_subset is not None:
                use &= validation_subset[targets.clip(0)]
            selected=np.flatnonzero(use.any(1))
            for first in range(0,len(selected),block):
                take=selected[first:first+block]
                xx,meta=ev.tensors(samples[take],np.full(len(take),w),x[take],False)
                here=use[take]
                ids=targets[take][here]
                assert not seen[ids].any()
                values[ids]=model(xx,meta)[here].numpy()
                seen[ids]=True
    if order is None:
        assert seen.all()
        return values
    assert seen[order].all()
    return values[order]


def monitor_validation_masks(val_rows):
    # Keep every artificial mask in inputs while scoring a locked subset of bird-window-mechanism units.
    rng=np.random.default_rng(SPEC["seed"]+762)
    panel=load_panel()
    windows=sequence(panel,np.flatnonzero(panel["split"]=="train"),SPEC["context"]).windows
    locus_window=np.empty(panel["gt"].shape[1],dtype=np.int64)
    for w,sites in enumerate(windows):
        locus_window[sites[sites>=0]]=w
    key=np.column_stack((val_rows[:,0],locus_window[val_rows[:,1]],val_rows[:,2]))
    _,index=np.unique(key,axis=0,return_inverse=True)
    groups=np.unique(index)
    keep=rng.choice(groups, size=min(250,len(groups)),replace=False)
    return np.flatnonzero(np.isin(index,keep))


def train_model(scale,smoke=False):
    torch.set_num_threads(SPEC["threads"])
    torch.set_num_interop_threads(1)
    rng=np.random.default_rng(SPEC["seed"])
    torch.manual_seed(SPEC["seed"])
    panel=load_panel()
    seq,ev,train,valid,test,val_rows=inputs(panel)
    subset=monitor_validation_masks(val_rows)
    cfg=CFG | SPEC[scale]
    model=LdEncoder(cfg,SPEC)
    optim=torch.optim.AdamW(model.parameters(),lr=.001,weight_decay=.01)
    when=(1,4) if smoke else (SPEC["epochs"],SPEC["steps"])
    epochs,steps=when
    data_hash=digest(PRIVATE/"panel.npz")
    split_hash=split_digest(train,valid,test)
    parameters=sum(p.numel() for p in model.parameters())
    state_folder=ROOT/("private" if smoke else "checkpoints")
    name=scale+("_smoke" if smoke else "")
    best_file=state_folder/f"{name}_best.pt"
    last_file=state_folder/f"{name}_last.pt"
    history=[]
    best=float("inf")
    best_epoch=0
    if last_file.exists():
        stop=torch.load(last_file,map_location="cpu",weights_only=True)
        if any(stop[k]!=v for k,v in (("spec",SPEC),("cfg",cfg),("data_sha",data_hash),("split_sha",split_hash))):
            raise ValueError("Checkpoint input or recipe mismatch")
        optim.load_state_dict(stop["optimizer"])
        model.load_state_dict(stop["state"])
        torch.random.set_rng_state(stop["torch_rng"])
        rng.bit_generator.state=stop["rng"]
        history,best,best_epoch=stop["history"],stop["best"],stop["best_epoch"]
        if best_epoch==len(history):
            save(best_file,{k:stop[k] for k in ("spec","cfg","state","data_sha","split_sha","best_epoch","best")})
    log(f"{name}: {parameters:,} parameters, {len(train)} train, {len(valid)} validation, {len(test)} locked test")
    for epoch in range(len(history)+1,epochs+1):
        tick=time.monotonic()
        cpu=time.process_time()
        total=0.
        n=0
        model.train()
        for step in range(steps):
            update=(epoch-1)*steps+step
            warm=max(2,steps//2)
            cosine=max(0,(update-warm)/(epochs*steps-warm))
            optim.param_groups[0]["lr"]=.001*min(1,(update+1)/warm)*(.20+.40*(1+math.cos(math.pi*cosine)))
            s=rng.choice(train,SPEC["batch"])
            w=rng.integers(len(seq.windows),size=len(s))
            x,y,hold=seq.get(s,w,rng.integers(len(MECHANISMS),size=len(s)),rng)
            xt,meta=ev.tensors(s,w,x,True)
            calls=torch.as_tensor(y[hold],dtype=torch.long)
            loss=F.cross_entropy(model(xt,meta)[hold],calls)
            optim.zero_grad(set_to_none=True)
            loss.backward()
            torch.nn.utils.clip_grad_norm_(model.parameters(),1.,error_if_nonfinite=True)
            optim.step()
            n+=len(calls)
            total+=loss.item()*len(calls)
            if step+1==steps or (step+1)%45==0:
                log(f"{name} epoch {epoch}/{epochs} step {step+1}/{steps} ({(update+1)/(epochs*steps):.1%})")
        take=subset[:10000] if smoke else subset
        truth=val_rows[take,3]
        score_pred=score(model,seq,ev,valid,val_rows,SPEC["batch"],take)
        val_loss=float(F.cross_entropy(torch.from_numpy(score_pred),torch.from_numpy(truth)).item())
        pred=score_pred.argmax(1)
        nonref=(pred>0)|(truth>0)
        if val_loss<best:
            best,best_epoch=val_loss,epoch
        history.append(dict(epoch=epoch,updates=epoch*steps,train_ce=total/n,train_masks=n,val_ce=val_loss,
                            val_accuracy=float((pred==truth).mean()), val_nrc=float((pred[nonref]==truth[nonref]).mean()),
                            val_masks=len(take), lr=optim.param_groups[0]["lr"],seconds=time.monotonic()-tick,
                            cpu_seconds=time.process_time()-cpu,rss_mib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024,
                            ld_gain=float(model.ld_gain.detach())))
        state=dict(spec=SPEC,cfg=cfg,state=model.state_dict(),data_sha=data_hash,split_sha=split_hash,
                   best_epoch=best_epoch,best=best,history=history,optimizer=optim.state_dict(),
                   torch_rng=torch.random.get_rng_state(),rng=rng.bit_generator.state)
        save(last_file,state)
        if best_epoch==epoch:
            save(best_file,{k:state[k] for k in ("spec","cfg","state","data_sha","split_sha","best_epoch","best")})
        pd.DataFrame(history).to_csv(ROOT/"logs"/f"{name}.tsv",sep="\t",index=False)
        log(f"{name} epoch {epoch}: validation CE {val_loss:.5f}, {history[-1]['seconds']:.1f}s, RSS {history[-1]['rss_mib']:.0f} MiB")
    write_json(ROOT/"results"/f"{name}_training.json",dict(parameters=parameters,updates=epochs*steps,
               best_epoch=best_epoch,epochs=epochs,train=len(train),validation=len(valid),test=len(test),
               tokens=epochs*steps*SPEC["batch"]*SPEC["context"], panel_sha256=data_hash,split_sha256=split_hash,
               wall_seconds=sum(z["seconds"] for z in history),peak_rss_mib=max(z["rss_mib"] for z in history)))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("scale",choices=["small","large"])
    p.add_argument("--smoke",action="store_true")
    a=p.parse_args()
    train_model(a.scale,a.smoke)
