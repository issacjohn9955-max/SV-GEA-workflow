"""Controlled three-width, multi-budget training with a portable device runner."""
import argparse
import math
import resource
import time

import numpy as np
import pandas as pd
import torch
from torch.nn import functional as F

from optimize.ld import Evidence, LdEncoder
from optimize.train import monitor_validation_masks, score
from scaling.evaluate import validation_rows
from scaling.train import partitions, sequence, split_digest
from src.common import CFG, MECHANISMS, PRIVATE, digest, load_panel, log, write_json
from src.training.train import save

from .settings import ROOT,SPEC


def prepare(panel):
    groups,valid,test=partitions(panel)
    train=groups["large"]
    seq=sequence(panel,train,SPEC["context"])
    original=sequence(panel,groups["baseline"],CFG["context"])
    val=validation_rows(original,np.flatnonzero(panel["split"]=="valid"),valid)
    ld=Evidence(seq,train,panel["component"],SPEC)
    return seq,ld,train,valid,test,val


def run(name,smoke):
    torch.set_num_threads(SPEC["threads"])
    torch.set_num_interop_threads(1)
    for directory in ("logs","checkpoints","results","private"):
        (ROOT/directory).mkdir(parents=True,exist_ok=True,mode=0o700 if directory=="private" else 0o755)
    torch.manual_seed(SPEC["seed"])
    rng=np.random.default_rng(SPEC["seed"]+910)
    panel=load_panel()
    seq,ev,train,valid,test,val=prepare(panel)
    subset=monitor_validation_masks(val)
    if smoke:
        subset=subset[:4000]
    cfg=CFG|SPEC["sizes"][name]
    model=LdEncoder(cfg,SPEC)
    optim=torch.optim.AdamW(model.parameters(),lr=.001,weight_decay=.01)
    epochs,steps=(1,4) if smoke else (SPEC["epochs"],SPEC["steps"])
    label=name+("_smoke" if smoke else "")
    history=[]
    best=float("inf")
    best_epoch=0
    last=ROOT/("private" if smoke else "checkpoints")/f"{label}_last.pt"
    best_file=last.with_name(f"{label}_best.pt")
    sha=digest(PRIVATE/"panel.npz")
    split_sha=split_digest(train,valid,test)
    if last.exists():
        state=torch.load(last,map_location="cpu",weights_only=True)
        assert state["config"]==cfg and state["spec"]==SPEC and state["panel_sha"]==sha and state["split_sha"]==split_sha
        assert state["device_type"]=="cpu"
        model.load_state_dict(state["state"])
        optim.load_state_dict(state["optimizer"])
        rng.bit_generator.state=state["rng"]
        torch.random.set_rng_state(state["cpu_rng"].cpu())
        history,best,best_epoch=state["history"],state["best"],state["best_epoch"]
        if state["best_epoch"]==len(history):
            save(best_file,weights(state))
        if not smoke and len(history)%3==0:
            preserve_budget(last.parent,label,len(history),best_file)
    parameters=sum(p.numel() for p in model.parameters())
    log(f"{label}: {parameters:,} parameters, device=cpu, train={len(train)}, val={len(valid)}, test={len(test)}")
    for epoch in range(len(history)+1,epochs+1):
        tick=time.monotonic()
        model.train()
        current_best=False
        train_loss,n=0.,0
        for step in range(steps):
            update=(epoch-1)*steps+step
            warm=max(2,steps//2)
            progress=max(0,(update-warm)/(epochs*steps-warm))
            lr=.001*min(1,(update+1)/warm)*(.18+.41*(1+math.cos(math.pi*progress)))
            optim.param_groups[0]["lr"]=lr
            s=rng.choice(train,SPEC["batch"])
            w=rng.integers(len(seq.windows),size=len(s))
            x,y,hold=seq.get(s,w,rng.integers(len(MECHANISMS),size=len(s)),rng)
            xt,meta=ev.tensors(s,w,x,True)
            target=torch.as_tensor(y[hold],dtype=torch.long)
            loss=F.cross_entropy(model(xt,meta)[hold],target)
            optim.zero_grad(set_to_none=True)
            loss.backward()
            torch.nn.utils.clip_grad_norm_(model.parameters(),1.,error_if_nonfinite=True)
            optim.step()
            train_loss+=loss.item()*len(target)
            n+=len(target)
            if (step+1)%90==0 or step+1==steps:
                log(f"{label} epoch {epoch}/{epochs} step {step+1}/{steps} ({(update+1)/(epochs*steps):.1%})")
        gt=val[subset,3]
        logits=score(model,seq,ev,valid,val,SPEC["batch"],subset)
        val_ce=F.cross_entropy(torch.from_numpy(logits),torch.from_numpy(gt)).item()
        acc=float((logits.argmax(1)==gt).mean())
        if val_ce<best:
            best,best_epoch,current_best=val_ce,epoch,True
        row=dict(epoch=epoch,updates=epoch*steps,train_ce=train_loss/n,train_masks=n,val_ce=val_ce,val_accuracy=acc,lr=lr,
                 seconds=time.monotonic()-tick,rss_mib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024)
        history.append(row)
        state=dict(state={k:v.detach().cpu() for k,v in model.state_dict().items()},optimizer=optim.state_dict(),
                   config=cfg,spec=SPEC,history=history,panel_sha=sha,split_sha=split_sha,best=best,best_epoch=best_epoch,
                   rng=rng.bit_generator.state,cpu_rng=torch.random.get_rng_state(),device_type="cpu")
        save(last,state)
        if current_best:
            save(best_file,weights(state))
        if not smoke and epoch%3==0:
            preserve_budget(last.parent,label,epoch,best_file)
        pd.DataFrame(history).to_csv(ROOT/"logs"/f"{label}.tsv",sep="\t",index=False)
        log(f"{label} epoch {epoch}: val CE={val_ce:.5f}, accuracy={acc:.3%}, {row['seconds']:.1f}s")
    write_json(ROOT/"results"/f"{label}_training.json",dict(parameters=parameters,updates=epochs*steps,best_epoch=best_epoch,
               train=len(train),validation=len(valid),test=len(test),device="cpu",
               wall_seconds=sum(t["seconds"] for t in history),
               rss_mib=max(t["rss_mib"] for t in history)))


def weights(s):
    return {k:s[k] for k in ("state","config","spec","panel_sha","split_sha","best","best_epoch")}


def preserve_budget(folder,name,epoch,source):
    import shutil
    temp=folder/f"{name}_budget{epoch}.tmp"
    shutil.copyfile(source,temp)
    temp.replace(folder/f"{name}_budget{epoch}.pt")


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("size",choices=SPEC["sizes"])
    p.add_argument("--device",choices=["cpu"],default="cpu")
    p.add_argument("--smoke",action="store_true")
    a=p.parse_args()
    run(a.size,a.smoke)
