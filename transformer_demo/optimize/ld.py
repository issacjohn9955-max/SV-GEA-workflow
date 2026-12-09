"""Training-only conditional genotype evidence and fixed physical attention."""
import numpy as np
import torch
from torch import nn

from src.common import NA
from src.models.encoder import Encoder


def evidence_for_window(raw, site_prior, k, shrinkage, min_calls):
    """Estimate P(neighbor GT | target GT) over jointly observed training calls."""
    n = raw.shape[1]
    calls = (raw.T[:, None, :] == np.arange(3)[None, :, None]).astype(np.float32)
    flat = calls.reshape(n*3, len(raw))
    counts = (flat @ flat.T).reshape(n,3,n,3).transpose(0,2,1,3)
    total = counts.sum((2,3))
    target_class = counts.sum(3)
    neighbor_class = counts.sum(2)
    prior = site_prior.astype(np.float32)
    conditional = (counts + shrinkage*prior[None,:,None,:])/(target_class[:,:,:,None]+shrinkage)
    likelihood = np.log(conditional) - np.log(prior)[None,:,None,:]
    mu = np.divide(counts, total[:,:,None,None], out=np.zeros_like(counts), where=total[:,:,None,None]>0)
    background = target_class[:,:,:,None]*neighbor_class[:,:,None,:]
    positive = counts>0
    enrichment = np.log(np.maximum(counts*total[:,:,None,None],1))-np.log(np.maximum(background,1))
    score = (mu*enrichment*positive).sum((2,3))*total/(total+100)
    score[total<min_calls] = -np.inf
    np.fill_diagonal(score,-np.inf)
    # Stable sort resolves ties reproducibly by variant order.
    idx0 = np.argsort(-score,axis=1,kind="stable")[:,:min(k,n)]
    ix = np.zeros((n,k),dtype=np.int64)
    ix[:,:idx0.shape[1]] = idx0
    table = np.zeros((n,k,6,3),dtype=np.float32)
    chosen = likelihood[np.arange(n)[:,None],idx0].transpose(0,1,3,2)
    signal = np.isfinite(score[np.arange(n)[:,None],idx0]) & (score[np.arange(n)[:,None],idx0]>0)
    table[:,:idx0.shape[1],:3] = chosen*signal[:,:,None,None]
    return ix,table


class Evidence:
    def __init__(self, seq, train, component, spec):
        self.seq = seq
        self.spec = spec
        unique = np.random.default_rng(spec["seed"]+760).permutation(np.unique(component[train]))
        folds = spec["ld_kinship_folds"]
        self.fold = np.full(len(component),-1,dtype=np.int64)
        for i,roots in enumerate(np.array_split(unique,folds)):
            self.fold[train[np.isin(component[train],roots)]] = i
        assert (self.fold[train]>=0).all()
        self.indices, self.tables, self.priors = [], [], []
        for f in (*range(folds),-1):
            reference = train[self.fold[train]!=f] if f>=0 else train
            p = np.stack([(seq.gt[reference]==j).sum(0)+.5 for j in range(3)],axis=1)
            p /= p.sum(1,keepdims=True)
            self.priors.append(torch.tensor(np.log(p[seq.windows.clip(0)]),dtype=torch.float32))
            self.indices.append([])
            self.tables.append([])
            for window in seq.windows:
                sites=window[window>=0]
                idx,table=evidence_for_window(seq.gt[np.ix_(reference,sites)],p[sites],spec["ld_neighbors"],
                                              spec["ld_shrinkage"],spec["min_pair_calls"])
                pad=len(window)-len(sites)
                self.indices[-1].append(np.pad(idx,((0,pad),(0,0))))
                self.tables[-1].append(np.pad(table,((0,pad),(0,0),(0,0),(0,0))))
        self.indices=torch.tensor(np.array(self.indices))
        self.tables=torch.tensor(np.array(self.tables))
        self.priors=torch.stack(self.priors)
        bp=seq.features["bp"]
        delta=(bp[:,:,None]-bp[:,None,:]).abs().float()
        decay=-torch.log1p(delta/100000.)
        slopes=torch.tensor([0.,.25,.65,1.])  # heads with different physical ranges
        self.bias=(decay[:,None]*slopes[None,:,None,None]).masked_fill(~seq.features["valid"][:,None,None,:],-torch.inf)

    def tensors(self,sample,window,x,training):
        xt,meta=self.seq.tensors(x,window,"cpu")
        if training:
            f=self.fold[sample]
            if (f<0).any():
                raise ValueError("Cross-fit evidence requires training individuals")
        else:
            f=np.full(len(sample),self.spec["ld_kinship_folds"])
        i=self.indices[f,window]
        neighbour=xt[torch.arange(len(xt))[:,None,None],i]
        index=neighbour[...,None,None].expand(-1,-1,-1,1,3)
        meta["ld"]=torch.gather(self.tables[f,window],dim=3,index=index).squeeze(3)
        meta["prior"]=self.priors[f,window]
        meta["attention_bias"]=self.bias[window]
        return xt,meta


class LdEncoder(Encoder):
    def __init__(self,cfg,spec):
        super().__init__(cfg)
        self.distance=None
        self.evidence=nn.Linear(3*spec["ld_neighbors"],cfg["hidden"],bias=False)
        self.ld_gain=nn.Parameter(torch.tensor(.15))
        for block in self.blocks:
            # CPU fused attention is compatible with a fixed mask and no attention dropout.
            # Residual and feed-forward dropout remain active.
            block.attention.dropout=0.

    def forward(self,x,meta):
        valid=meta["valid"]
        evidence=meta["ld"]
        z=self.drop(self.features(x,meta)+self.evidence(evidence.flatten(-2))*valid[...,None])
        for block in self.blocks:
            z,_=block(z,meta["attention_bias"])
        hidden=self.norm(z)*valid[...,None]
        logits=self.head(hidden)+meta["prior"]+self.ld_gain*evidence.sum(2)
        return logits
