"""Windowed genotype encoders with shared features and a training-only prior."""
import math

import torch
from torch import nn
from torch.nn import functional as F

from src.common import PAD


class Features(nn.Module):
    def __init__(self, d, physical):
        super().__init__()
        self.physical = physical
        self.genotype = nn.Embedding(6, d, padding_idx=PAD)
        self.chromosome = nn.Embedding(40, d, padding_idx=0)
        self.sv_type = nn.Embedding(3, d, padding_idx=2)
        self.continuous = nn.Linear(17, d)
        self.register_buffer("periods", torch.tensor([2e4, 8e4, 3.2e5, 1.28e6, 5.12e6, 20.48e6]))
        self.norm = nn.LayerNorm(d)

    def forward(self, x, meta):
        bp = meta["bp"].float()
        phase = 2 * math.pi * bp[..., None] / self.periods
        rank = torch.linspace(-1, 1, x.shape[1], device=x.device)[None, :, None].expand(len(x), -1, -1)
        physical = torch.cat((phase.sin(), phase.cos(), meta["gap"][..., None]), dim=-1)
        if not self.physical:
            physical = torch.zeros_like(physical)
        dense = torch.cat((physical, rank, meta["length"][..., None], meta["prior"][..., 1:]), dim=-1)
        features = self.genotype(x) + self.chromosome(meta["chrom"]) + self.sv_type(meta["kind"]) + self.continuous(dense)
        return self.norm(features) * meta["valid"][..., None]


class Attention(nn.Module):
    def __init__(self, d, h, dropout):
        super().__init__()
        self.h = h
        self.dk = d // h
        self.qkv = nn.Linear(d, 3 * d)
        self.out = nn.Linear(d, d)
        self.dropout = dropout

    def forward(self, z, bias, capture=False):
        b, length, d = z.shape
        q, k, v = self.qkv(z).reshape(b, length, 3, self.h, self.dk).permute(2, 0, 3, 1, 4).unbind(0)
        att = None
        if capture:
            att = (q @ k.transpose(-1, -2) / math.sqrt(self.dk) + bias).softmax(dim=-1)
            output = att @ v
        else:
            output = F.scaled_dot_product_attention(q, k, v, attn_mask=bias,
                                                     dropout_p=self.dropout if self.training else 0.)
        return self.out(output.transpose(1, 2).reshape(b, length, d)), att


class Block(nn.Module):
    def __init__(self, d, h, ffn, dropout):
        super().__init__()
        self.norm1 = nn.LayerNorm(d)
        self.norm2 = nn.LayerNorm(d)
        self.attention = Attention(d, h, dropout)
        self.ffn = nn.Sequential(nn.Linear(d, ffn), nn.GELU(), nn.Dropout(dropout), nn.Linear(ffn, d))
        self.drop = nn.Dropout(dropout)

    def forward(self, z, bias, capture=False):
        delta, attention = self.attention(self.norm1(z), bias, capture)
        z = z + self.drop(delta)
        return z + self.drop(self.ffn(self.norm2(z))), attention


class Encoder(nn.Module):
    def __init__(self, cfg, model="T1"):
        super().__init__()
        d, h = cfg["hidden"], cfg["heads"]
        self.variant = model
        self.physical = model != "T_no_bp"
        self.features = Features(d, self.physical)
        self.drop = nn.Dropout(cfg["dropout"])
        if model == "B2":
            self.convolutions = nn.ModuleList(nn.Conv1d(d, d, 7, padding=3*dilation, dilation=dilation)
                                              for dilation in (1, 2, 4))
        else:
            self.distance = nn.Embedding(29, h) if self.physical else None
            if self.distance is not None:
                nn.init.zeros_(self.distance.weight)
            self.blocks = nn.ModuleList(Block(d, h, cfg["ffn"], cfg["dropout"]) for _ in range(cfg["layers"]))
        self.norm = nn.LayerNorm(d)
        self.head = nn.Linear(d, 3)
        nn.init.zeros_(self.head.weight)
        nn.init.zeros_(self.head.bias)

    def forward(self, x, meta, capture=False):
        valid = meta["valid"]
        z = self.drop(self.features(x, meta))
        attention = []
        if self.variant == "B2":
            for conv in self.convolutions:
                z = (z + self.drop(F.gelu(conv(z.transpose(1, 2)).transpose(1, 2)))) * valid[..., None]
        else:
            bias = torch.zeros_like(valid[:, None, None, :], dtype=z.dtype)
            if self.distance is not None:
                p = meta["bp"]
                bucket = (p[:, :, None] - p[:, None, :]).abs().add(1).float().log2().long().clamp(max=28)
                bias = self.distance(bucket).permute(0, 3, 1, 2)
            bias = bias.masked_fill(~valid[:, None, None, :], -torch.inf)
            for block in self.blocks:
                z, weights = block(z, bias, capture)
                if capture:
                    attention.append(weights)
        hidden = self.norm(z) * valid[..., None]
        pooled = hidden.sum(1) / valid.sum(1, keepdim=True)
        logits = self.head(hidden) + meta["prior"]
        return logits, hidden, pooled, attention
