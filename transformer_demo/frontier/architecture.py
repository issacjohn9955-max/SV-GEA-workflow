"""Compare model family and unique individuals in paired LOCO GEA pilots."""
import argparse
import math
import time

import numpy as np
import pandas as pd
import torch
from torch import nn
from torch.nn import functional as F
from threadpoolctl import threadpool_limits

from optimize.ld import Evidence,LdEncoder
from scaling.train import sequence
from src.common import CFG,MECHANISMS,PRIVATE,digest,load_panel,log,write_json
from src.models.encoder import Encoder
from src.training.train import save,split_indices
from .gea import CANDIDATE_CHROM,SEED,STEPS,evaluate_spatial
from .settings import ROOT,SPEC

R=ROOT/"results"


class LdCNN(Encoder):
    """Residual local sequence model with the same cross-fitted LD inputs."""
    def __init__(self,cfg):
        super().__init__(cfg,model="B2")
        self.evidence=nn.Linear(3*SPEC["ld_neighbors"],cfg["hidden"],bias=False)
        self.ld_gain=nn.Parameter(torch.tensor(.15))

    def forward(self,x,meta):
        bit=meta["valid"][...,None]
        ld=meta["ld"]
        z=self.drop(self.features(x,meta)+self.evidence(ld.flatten(-2))*bit)
        for conv in self.convolutions:
            z=(z+self.drop(F.gelu(conv(z.transpose(1,2)).transpose(1,2))))*bit
        return self.head(self.norm(z)*bit)+meta["prior"]+self.ld_gain*ld.sum(2)


def half_components(train,component,fold):
    rng=np.random.default_rng(SEED+100+fold)
    roots=rng.permutation(np.unique(component[train]))
    chosen=[]
    count=0
    goal=len(train)//2
    for root in roots:
        members=train[component[train]==root]
        if count+len(members)>goal:
            continue
        chosen.append(members)
        count+=len(members)
        if count==goal:
            break
    if count!=goal:
        raise ValueError("Cannot retain exactly half the cohort as intact kinship components")
    return np.sort(np.concatenate(chosen))


def setup_seq(panel,train):
    hold=panel["chrom"]!=CANDIDATE_CHROM
    off={k:panel[k][hold] for k in ("chrom","bp","kind","sv_length","gap")}
    off["gt"]=panel["gt"][:,hold]
    seq=sequence(off,train,SPEC["context"])
    return seq,Evidence(seq,train,panel["component"],SPEC)


def fit(panel,train,variant,fold,amount):
    tag=f"arch_f{fold}_{variant}_{amount}"
    cfg=CFG|SPEC["sizes"]["small"]
    torch.manual_seed(SEED+10*fold)
    seed=SEED+10*fold
    seq,ev=setup_seq(panel,train)
    model=LdCNN(cfg) if variant=="cnn" else LdEncoder(cfg,SPEC)
    cp=ROOT/"checkpoints"/f"{tag}.pt"
    native=ROOT/"checkpoints"/f"loco_chr22_fold{fold}.pt"
    sha=digest(PRIVATE/"panel.npz")
    if variant=="attention" and amount=="full" and native.exists():
        baseline=torch.load(native,weights_only=True,map_location="cpu")
        assert baseline["sha"]==sha and baseline["spec"]==SPEC and baseline["steps"]==STEPS
        model.load_state_dict(baseline["state"])
        return model.eval(),seq,ev
    if cp.exists():
        weights=torch.load(cp,weights_only=True,map_location="cpu")
        assert weights["sha"]==sha and weights["spec"]==SPEC and weights["train_count"]==len(train)
        model.load_state_dict(weights["state"])
        return model.eval(),seq,ev
    opt=torch.optim.AdamW(model.parameters(),lr=.001,weight_decay=.01)
    rand=np.random.default_rng(seed)
    tick=time.monotonic()
    total=0.
    for step in range(STEPS):
        lr=.001*min(1,(step+1)/90)*(.20+.80*(1+math.cos(math.pi*step/STEPS))/2)
        opt.param_groups[0]["lr"]=lr
        s=rand.choice(train,SPEC["batch"])
        w=rand.integers(len(seq.windows),size=len(s))
        x,y,mask=seq.get(s,w,rand.integers(len(MECHANISMS),size=len(s)),rand)
        x,meta=ev.tensors(s,w,x,True)
        loss=F.cross_entropy(model(x,meta)[mask],torch.as_tensor(y[mask],dtype=torch.long))
        opt.zero_grad(set_to_none=True)
        loss.backward()
        torch.nn.utils.clip_grad_norm_(model.parameters(),1.,error_if_nonfinite=True)
        opt.step()
        total+=loss.item()
        if (step+1)%90==0:
            log(f"{tag}: {step+1}/{STEPS} steps")
    save(cp,dict(state=model.state_dict(),spec=SPEC,sha=sha,train_count=len(train)))
    write_json(R/f"{tag}_train.json",dict(wall_seconds=time.monotonic()-tick,train=len(train),steps=STEPS,
                                             average_batch_ce=total/STEPS))
    return model.eval(),seq,ev


def run(fold):
    torch.set_num_threads(12)
    torch.set_num_interop_threads(1)
    panel=load_panel()
    full,_,test=split_indices(panel,f"fold{fold}")
    assert set(panel["component"][full]).isdisjoint(panel["component"][test])
    assert set(panel["block"][full]).isdisjoint(panel["block"][test])
    subs={"half":half_components(full,panel["component"],fold),"full":full}
    collected=[]
    for amount,train in subs.items():
        for variant in ("attention","cnn"):
            tag=f"arch_f{fold}_{variant}_{amount}"
            if not (R/f"{tag}_audit.json").exists():
                m,seq,ev=fit(panel,train,variant,fold,amount)
                with threadpool_limits(limits=4):
                    evaluate_spatial(panel,train,test,seq,ev,m,fold,traditional_train=full,tag=tag,
                                     extra_equal_df=True,residualize=True)
                del m,seq,ev
            f=pd.read_csv(R/f"{tag}_simulation_metrics.tsv",sep="\t")
            collected.append(f.assign(fold=fold,architecture=variant,training_size=amount,train_birds=len(train)))
    pd.concat(collected,ignore_index=True).to_csv(R/f"architecture_fold{fold}.tsv",sep="\t",index=False)
    log(f"Finished paired architecture/data replication for fold{fold}")


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("fold",choices=[0,1],type=int)
    run(p.parse_args().fold)
