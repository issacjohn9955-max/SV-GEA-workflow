"""Reproducible mixed-mask pretraining with epoch-level recovery."""
import argparse
import math
import resource
import sys
import time

import numpy as np
import pandas as pd
import torch
from torch.nn import functional as F

from src.common import CFG, CHECKPOINTS, LOGS, MECHANISMS, PRIVATE, REPORTS, RESULTS, digest, load_panel, log, write_json
from src.data.sequence import Sequences, batches, pairs
from src.models.encoder import Encoder


def configure():
    torch.set_num_threads(CFG["threads"])
    torch.set_num_interop_threads(1)
    torch.manual_seed(CFG["seed"])
    return torch.device("cpu")


def split_indices(panel, mode):
    split = panel["split"]
    if mode == "main":
        return tuple(np.flatnonzero(split == name) for name in ("train", "valid", "test"))
    fold = int(mode[-1])
    test = panel["fold"] == fold
    excluded = np.isin(panel["component"], panel["component"][test])
    allowed = ~excluded
    rng = np.random.default_rng(CFG["seed"] + fold)
    roots = rng.permutation(np.unique(panel["component"][allowed]))
    valid = allowed & np.isin(panel["component"], roots[:round(.15*len(roots))])
    train = allowed & ~valid
    return tuple(np.flatnonzero(mask) for mask in (train, valid, test))


def validation(model, seq, ss, ww, device):
    rng = np.random.default_rng(CFG["seed"] + 22)
    totals = np.zeros(5)
    model.eval()
    with torch.inference_mode():
        offset = 0
        for s, w in batches(ss, ww, CFG["batch"]):
            mech = np.arange(offset, offset + len(s)) % len(MECHANISMS)
            offset += len(s)
            x, original, hold = seq.get(s, w, mech, rng)
            inputs, meta = seq.tensors(x, w, device)
            prediction = model(inputs, meta)[0][hold]
            truth = torch.tensor(original[hold], dtype=torch.long, device=device)
            first = prediction.argmax(dim=1)
            eligible = (first > 0) | (truth > 0)
            equals = first == truth
            totals += (F.cross_entropy(prediction, truth, reduction="sum").item(), len(truth),
                       equals.sum().item(), (equals & eligible).sum().item(), eligible.sum().item())
    return dict(val_loss=float(totals[0]/totals[1]), val_accuracy=float(totals[2]/totals[1]), val_nrc=float(totals[3]/max(1, totals[4])),
                val_masks=int(totals[1]))


def parameter_table(model):
    return {child: sum(p.numel() for p in module.parameters()) for child, module in model.named_children()}


def save(path, state):
    tmp = path.with_suffix(".tmp")
    torch.save(state, tmp)
    tmp.replace(path)


def run(mode, variant, smoke=False):
    device = configure()
    panel = load_panel()
    train, valid, test = split_indices(panel, mode)
    seq = Sequences(panel, train)
    rng = np.random.default_rng(CFG["seed"])
    rng_eval = np.random.default_rng(CFG["seed"]+21)
    windows = np.arange(len(seq.windows))
    sv, wv = pairs(valid, windows)
    sample_check = rng_eval.choice(len(sv), size=min(2000, len(sv)), replace=False)
    sv, wv = sv[sample_check], wv[sample_check]
    model = Encoder(CFG, variant).to(device)
    epochs = CFG["epochs"] if mode == "main" else CFG["spatial_epochs"]
    steps = CFG["steps"] if mode == "main" else CFG["spatial_steps"]
    if smoke:
        epochs, steps = 2, 6
        sv, wv = sv[:96], wv[:96]
    name = ("smoke_" if smoke else "") + mode + "_" + variant
    optimizer = torch.optim.AdamW(model.parameters(), lr=CFG["lr"], weight_decay=.01)
    layout = parameter_table(model)
    total = sum(layout.values())
    last = (PRIVATE if smoke else CHECKPOINTS) / (name + "_last.pt")
    best = (PRIVATE if smoke else CHECKPOINTS) / (name + "_best.pt")
    start_epoch, best_loss, best_epoch = 1, float("inf"), 0
    history = []
    panel_sha = digest(PRIVATE / "panel.npz")
    if last.exists():
        ckpt = torch.load(last, weights_only=True, map_location=device)
        if ckpt["config"] != CFG or ckpt["model"] != variant or ckpt["panel_sha256"] != panel_sha:
            raise ValueError(f"Checkpoint settings differ for {name}")
        start_epoch, best_loss, best_epoch = ckpt["epoch"] + 1, ckpt["best_loss"], ckpt["best_epoch"]
        model.load_state_dict(ckpt["state"])
        optimizer.load_state_dict(ckpt["optimizer"])
        torch.random.set_rng_state(ckpt["torch_rng"])
        rng.bit_generator.state = ckpt["rng"]
        history = ckpt["history"]
        if best_epoch == ckpt["epoch"]:
            save(best, {k: ckpt[k] for k in ("config", "model", "state", "epoch", "best_loss", "panel_sha256")})
    log(f"{name}: {device} float32, {len(train)} train / {len(valid)} validation / {len(test)} test, {total:,} parameters")
    if smoke:
        b, length, d, h = CFG["batch"], CFG["context"], CFG["hidden"], CFG["heads"]
        write_json(RESULTS / "architecture.json", {"parameters": layout, "total": total, "trainable": total,
                    "shapes": {"tokens": [b,length], "hidden": [b,length,d], "Q_K_V_each": [b,h,length,d//h],
                               "attention_logits": [b,h,length,length], "classifier_logits": [b,length,3], "pooled": [b,d],
                               "ffn_intermediate": [b,length,CFG["ffn"]]},
                    "device": str(device), "dtype":"float32", "threads":CFG["threads"], "torch":str(torch.__version__)})
        (REPORTS / "02_model_architecture.md").write_text(f"""# 02　ChickenSV-Transformer 实际架构

PyTorch {torch.__version__}，CPU float32，{CFG['threads']} 个计算线程。训练批次 B={b}，窗口 L={length}，通道 D={d}，头数 H={h}，每头 dₖ={d//h}，{CFG['layers']} 层预归一化 Encoder，FFN 宽度 {CFG['ffn']}。模型共 {total:,} 个参数，全部参与训练。分模块计数及实际尺寸在 `results/architecture.json`。

## 数据流与数学

每只鸡的基因型 Token 与染色体、INS/DEL 类别和连续特征相加。连续特征含六种频率、各自正弦余弦、前一位点物理距离、窗内秩、变异长度和训练折位点先验的两个对数项。位点先验对计数加 0.5 后归一化，回归到输出端作为三分类的对数偏置，供 CNN 和 Transformer 共用。
训练先验让网络从频率已知的起点学习个体上下文。编码器没有独立位点词表。

`qkv` 将 [B,L,D] 一次投影成 [B,L,3D]，重排为 Q、K、V 三个 [B,H,L,dₖ] 张量。Q 表示当前位置要读取的模式，K 表示其他位置可被匹配的模式，V 表示匹配后传递的特征向量。
每一对 i、j 的未归一化分数由 Qᵢ 和 Kⱼ 的内积除以 √dₖ，加上物理距离桶在该头的可训练偏置。若独立分量近似方差 1，dₖ 项加和的方差近似 dₖ，因此除以 √dₖ 会压住分数尺度。
以 dₖ={d//h} 为例，内积 6 的缩放分数约为 {6/math.sqrt(d//h):.2f}，再加该距离桶的偏置。Softmax 在每个 query 的有效 key 轴归一化，PAD 不被读取。模型双向读取窗两侧，NA 保持为一种可见输入状态。
各头对 V 做加权平均后拼接还原 [B,L,D]。注意力和 FFN 前均做 LayerNorm，加性残差为原特征和梯度保留直达路径。FFN 在每个位置执行 D→{CFG['ffn']}→D 的非线性变换。
输出 [B,L,3] 三分类 logits，经 Softmax 得预测剂量概率。有效位点隐藏状态取均值得到 [B,D]。每次只计算 L² 个位置对，每头每窗 {length**2:,}，染色体间无注意力。

## 速度测量

`logs/smoke_main_T1.tsv` 保存真实试跑每轮 CPU 秒、墙钟秒、峰值 RSS 及累计 Token 数。RSS 是整个进程的历史峰值，包含数据、模型和运行库。
""", encoding="utf-8")
    epoch_iterator = range(start_epoch, epochs + 1) if start_epoch - 1 - best_epoch < CFG["patience"] else ()
    for epoch in epoch_iterator:
        tick = time.monotonic()
        cpu_tick = time.process_time()
        model.train()
        total_loss, total_n, grad_norm = 0., 0, 0.
        for step in range(steps):
            update = (epoch - 1)*steps + step
            warm = max(4, steps//2)
            progress = max(0., (update-warm)/max(1, epochs*steps-warm))
            rate = CFG["lr"] * min(1., (update+1)/warm) * (.15 + .85*(1 + math.cos(math.pi * progress))/2)
            optimizer.param_groups[0]["lr"] = rate
            sample = rng.choice(train, size=CFG["batch"])
            window = rng.choice(windows, size=CFG["batch"])
            mechanics = rng.integers(len(MECHANISMS), size=CFG["batch"])
            x, original, mask = seq.get(sample, window, mechanics, rng)
            inputs, meta = seq.tensors(x, window, device)
            truth = torch.tensor(original[mask], dtype=torch.long, device=device)
            logits = model(inputs, meta)[0]
            loss = F.cross_entropy(logits[mask], truth)
            optimizer.zero_grad(set_to_none=True)
            loss.backward()
            norm = torch.nn.utils.clip_grad_norm_(model.parameters(), 1., error_if_nonfinite=True)
            optimizer.step()
            total_loss += loss.item()*len(truth)
            total_n += len(truth)
            grad_norm += norm.item()
        metrics = validation(model, seq, sv, wv, device)
        if metrics["val_loss"] < best_loss:
            best_loss, best_epoch = metrics["val_loss"], epoch
        row = dict(epoch=epoch, train_loss=total_loss/total_n, train_masks=total_n, **metrics,
                   lr=rate, grad_norm=grad_norm/steps, wall_seconds=time.monotonic()-tick,
                   process_cpu_seconds=time.process_time()-cpu_tick,
                   peak_rss_mib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024,
                   token_slots=steps*CFG["batch"]*CFG["context"], best_epoch=best_epoch)
        history.append(row)
        checkpoint = dict(config=CFG, model=variant, panel_sha256=panel_sha, epoch=epoch, best_loss=best_loss, best_epoch=best_epoch,
                          state=model.state_dict(), optimizer=optimizer.state_dict(), history=history,
                          rng=rng.bit_generator.state, torch_rng=torch.random.get_rng_state())
        save(last, checkpoint)
        if best_epoch == epoch:
            save(best, {k: checkpoint[k] for k in ("config", "model", "state", "epoch", "best_loss", "panel_sha256")})
        pd.DataFrame(history).to_csv(LOGS / f"{name}.tsv", sep="\t", index=False)
        log(f"{name} epoch {epoch}/{epochs}, loss {row['train_loss']:.4f}, validation {row['val_loss']:.4f}, "
            f"accuracy {row['val_accuracy']:.4f}, NRC {row['val_nrc']:.4f}, {row['wall_seconds']:.1f} s")
        if epoch - best_epoch >= CFG["patience"]:
            break
    pd.DataFrame(history).to_csv(LOGS / f"{name}.tsv", sep="\t", index=False)
    write_json(RESULTS / f"{name}_training.json",
               dict(checkpoint=best.name, best_epoch=best_epoch, epochs_completed=len(history), device=str(device),
                    total_seconds=sum(x["wall_seconds"] for x in history), parameters=total,
                    python=sys.version.split()[0], torch=str(torch.__version__), train=len(train),
                    validation=len(valid), test=len(test), stopped_early=len(history)<epochs))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("mode", choices=["main", "fold0", "fold1", "fold2"])
    parser.add_argument("model", choices=["T1", "B2", "T_no_bp"])
    parser.add_argument("--smoke", action="store_true")
    args = parser.parse_args()
    run(args.mode, args.model, args.smoke)
