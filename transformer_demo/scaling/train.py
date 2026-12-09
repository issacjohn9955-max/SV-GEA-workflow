"""Joint scaling of width, genomic context and available training individuals."""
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

from src.common import CFG, MECHANISMS, NA, PRIVATE, digest, load_panel, log, write_json
from src.data.sequence import Sequences, batches, pairs
from src.models.encoder import Encoder
from src.training.train import save

ROOT = Path(__file__).resolve().parent
SPEC = json.loads((ROOT / "configs/joint.json").read_text())
SCALES = ("medium", "large")


def config(variant):
    return CFG | {k: v for k, v in SPEC[variant].items() if k != "promote"} | {
        "epochs": SPEC["epochs"], "patience": SPEC["patience"], "threads": SPEC["threads_per_worker"]
    }


def partitions(panel):
    """Nested promotion of whole validation components, preserving every original test bird."""
    split, comp = panel["split"], panel["component"]
    base = np.flatnonzero(split == "train")
    valid = np.flatnonzero(split == "valid")
    test = np.flatnonzero(split == "test")
    order = np.random.default_rng(SPEC["seed"] + 501).permutation(np.unique(comp[valid]))
    choices = {}
    promoted = np.empty(0, dtype=int)
    selected = set()
    for scale in SCALES:
        goal = SPEC[scale]["promote"]
        for root in order:
            group = valid[comp[valid] == root]
            if root not in selected and len(promoted) + len(group) <= goal:
                promoted = np.r_[promoted, group]
                selected.add(root)
            if len(promoted) == goal:
                break
        if len(promoted) != goal:
            raise RuntimeError(f"Cannot promote exactly {goal} individuals as intact groups")
        choices[scale] = np.sort(np.r_[base, promoted])
    common_valid = np.setdiff1d(valid, promoted)
    for index in [base, *choices.values()]:
        assert set(comp[index]).isdisjoint(comp[common_valid])
        assert set(comp[index]).isdisjoint(comp[test])
    assert set(comp[common_valid]).isdisjoint(comp[test])
    return {"baseline": base, **choices}, common_valid, test


def make_windows(chromosomes, size):
    output = []
    for c in np.unique(chromosomes):
        sites = np.flatnonzero(chromosomes == c)
        for first in range(0, len(sites), size):
            chosen = sites[first:first + size]
            output.append(np.pad(chosen, (0, size-len(chosen)), constant_values=-1))
    return np.stack(output)


def sequence(panel, train, length):
    fields = {key: panel[key] for key in ("gt", "chrom", "bp", "kind", "sv_length", "gap")}
    fields["windows"] = make_windows(fields["chrom"], length)
    return Sequences(fields, train)


def validation(model, seq, samples, windows, batch):
    rng = np.random.default_rng(SPEC["seed"] + 511)
    model.eval()
    totals = np.zeros(5)
    offset = 0
    with torch.inference_mode():
        for s, w in batches(samples, windows, batch):
            schemes = np.arange(offset, offset + len(s)) % len(MECHANISMS)
            offset += len(s)
            x, truth, mask = seq.get(s, w, schemes, rng)
            inputs, meta = seq.tensors(x, w, "cpu")
            logits = model(inputs, meta)[0][mask]
            y = torch.as_tensor(truth[mask], dtype=torch.long)
            pred = logits.argmax(1)
            nr = (pred > 0) | (y > 0)
            good = pred == y
            totals += [F.cross_entropy(logits, y, reduction="sum").item(),len(y),good.sum().item(),
                       (good & nr).sum().item(),nr.sum().item()]
    a,b,c,d,e = (float(x) for x in totals)
    return {"val_loss":a/b,"val_n":int(b),"val_accuracy":c/b,"val_nrc":d/e}


def run(scale, smoke=False):
    cfg = config(scale)
    torch.set_num_threads(cfg["threads"])
    torch.set_num_interop_threads(1)
    torch.manual_seed(SPEC["seed"])
    rng = np.random.default_rng(SPEC["seed"])
    rng_val = np.random.default_rng(SPEC["seed"] + 510)
    panel = load_panel()
    partitions_by_scale, valid, test = partitions(panel)
    train = partitions_by_scale[scale]
    seq = sequence(panel, train, cfg["context"])
    model = Encoder(cfg)
    optim = torch.optim.AdamW(model.parameters(), lr=cfg["lr"], weight_decay=.01)
    total = sum(p.numel() for p in model.parameters())
    epochs, steps = (1, 8) if smoke else (cfg["epochs"], cfg["steps"])
    windows = np.arange(len(seq.windows))
    sv,wv = pairs(valid, windows)
    take = rng_val.choice(len(sv), min(len(sv), 64 if smoke else SPEC["validation_windows"]), replace=False)
    sv,wv = sv[take],wv[take]
    name = f"{scale}_smoke" if smoke else scale
    last = ROOT/"checkpoints"/f"{name}_last.pt"
    best = ROOT/"checkpoints"/f"{name}_best.pt"
    sha = digest(PRIVATE/"panel.npz")
    progress, best_epoch, best_loss = [], 0, math.inf
    if last.exists():
        state = torch.load(last, weights_only=True, map_location="cpu")
        if state["config"] != cfg or state["panel_sha256"] != sha or state["split_sha256"] != split_digest(train,valid,test):
            raise ValueError(f"{last.name} belongs to different input or configuration")
        model.load_state_dict(state["state"])
        optim.load_state_dict(state["optimizer"])
        torch.random.set_rng_state(state["torch_rng"])
        rng.bit_generator.state = state["rng"]
        progress, best_epoch, best_loss = state["history"],state["best_epoch"],state["best_loss"]
        if state["epoch"] == best_epoch:
            save(best, best_state(state))
    log(f"{name} starts at epoch {len(progress)+1}, params={total:,}, context={cfg['context']}, "
        f"train/valid/test={len(train)}/{len(valid)}/{len(test)}, threads={cfg['threads']}, affinity={len(__import__('os').sched_getaffinity(0))}")
    for epoch in range(len(progress)+1, epochs+1):
        if progress and epoch-1-best_epoch >= cfg["patience"]:
            break
        model.train()
        tick = time.monotonic()
        tick_cpu = time.process_time()
        losses, labels, gradients = 0.,0,0.
        for step in range(steps):
            update = (epoch-1)*steps+step
            warm = max(4,steps//2)
            fraction = max(0.,(update-warm)/max(1,epochs*steps-warm))
            lr = cfg["lr"] * min(1.,(update+1)/warm) * (.15 + .85*(1+math.cos(math.pi*fraction))/2)
            optim.param_groups[0]["lr"] = lr
            s = rng.choice(train, cfg["batch"])
            w = rng.choice(windows, cfg["batch"])
            x, y, hold = seq.get(s,w,rng.integers(len(MECHANISMS),size=len(s)),rng)
            x, meta = seq.tensors(x,w,"cpu")
            logits = model(x,meta)[0][hold]
            gt = torch.as_tensor(y[hold],dtype=torch.long)
            loss = F.cross_entropy(logits,gt)
            optim.zero_grad(set_to_none=True)
            loss.backward()
            norm = torch.nn.utils.clip_grad_norm_(model.parameters(),1.,error_if_nonfinite=True)
            optim.step()
            losses += loss.item()*len(gt)
            labels += len(gt)
            gradients += norm.item()
            if (step+1)%30==0 or step+1==steps:
                log(f"{name} epoch {epoch}/{epochs} step {step+1}/{steps} ({((epoch-1)*steps+step+1)/(epochs*steps):.1%})")
        scores = validation(model,seq,sv,wv,cfg["batch"])
        if scores["val_loss"] < best_loss:
            best_epoch,best_loss = epoch,scores["val_loss"]
        row = dict(epoch=epoch, train_loss=losses/labels, train_masks=labels, **scores,
                   lr=lr, grad_norm=gradients/steps, time_seconds=time.monotonic()-tick,
                   cpu_seconds=time.process_time()-tick_cpu,
                   token_slots=steps*cfg["batch"]*cfg["context"],
                   rss_mib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024)
        progress.append(row)
        state = dict(epoch=epoch, best_epoch=best_epoch,best_loss=best_loss,state=model.state_dict(),
                     optimizer=optim.state_dict(),config=cfg, panel_sha256=sha, split_sha256=split_digest(train,valid,test),
                     history=progress,torch_rng=torch.random.get_rng_state(),rng=rng.bit_generator.state)
        save(last,state)
        if epoch==best_epoch:
            save(best,best_state(state))
        pd.DataFrame(progress).to_csv(ROOT/"logs"/f"{name}.tsv",sep="\t",index=False)
        log(f"{name} epoch {epoch}/{epochs} validation cross-entropy={scores['val_loss']:.5f}, "
            f"accuracy={scores['val_accuracy']:.4f}, NRC={scores['val_nrc']:.4f}, {row['time_seconds']:.1f}s, RSS={row['rss_mib']:.0f} MiB")
    write_json(ROOT/"results"/f"{name}_train.json",dict(
        epochs_requested=epochs, epochs=len(progress), best_epoch=best_epoch, config=cfg, device="cpu",
        train=len(train), validation=len(valid), test=len(test), parameters=total, region_sites=seq.gt.shape[1],
        actual_train_observed=int((seq.gt[train] < NA).sum()),  windows=len(seq.windows),
        token_slots=sum(r["token_slots"] for r in progress), masking_events=sum(r["train_masks"] for r in progress),
        seconds=sum(r["time_seconds"] for r in progress), peak_rss_mib=max(r["rss_mib"] for r in progress),
        split_sha256=split_digest(train,valid,test),panel_sha256=sha))


def best_state(state):
    return {k:state[k] for k in ("epoch","best_loss","state","config","panel_sha256","split_sha256")}


def split_digest(train,valid,test):
    import hashlib
    return hashlib.sha256(json.dumps([a.tolist() for a in (train,valid,test)]).encode()).hexdigest()


if __name__ == "__main__":
    a = argparse.ArgumentParser()
    a.add_argument("scale", choices=SCALES)
    a.add_argument("--smoke", action="store_true")
    args=a.parse_args()
    run(args.scale,args.smoke)
