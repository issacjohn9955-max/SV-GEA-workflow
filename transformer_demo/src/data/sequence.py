"""Window features and paired masking for all model families."""
import numpy as np
import torch

from src.common import MASK, NA, PAD

RATES = (.05, .15, .30, .15, .15)


class Sequences:
    def __init__(self, panel, training):
        self.gt = panel["gt"]
        self.windows = panel["windows"]
        valid = self.windows >= 0
        ix = self.windows.clip(0)
        self.g = np.where(valid[None], self.gt[:, ix], PAD)
        self.training = np.asarray(training)
        observed_train = self.gt[self.training]
        prior = np.stack([(observed_train == k).sum(axis=0) + .5 for k in range(3)], axis=-1)
        prior /= prior.sum(axis=-1, keepdims=True)
        self.prior = prior
        self.site_missing = (observed_train == NA).mean(axis=0)
        self.features = {
            "valid": torch.from_numpy(valid),
            "chrom": torch.from_numpy(np.where(valid, panel["chrom"][ix], 0)),
            "bp": torch.from_numpy(np.where(valid, panel["bp"][ix], 0)),
            "kind": torch.from_numpy(np.where(valid, panel["kind"][ix], 2)),
            "length": torch.tensor(np.log1p(np.abs(panel["sv_length"][ix])) / 10, dtype=torch.float32),
            "gap": torch.tensor(np.log1p(panel["gap"][ix]) / 14, dtype=torch.float32),
            "prior": torch.tensor(np.log(prior[ix]), dtype=torch.float32),
        }

    def get(self, sample, window, mechanism=None, rng=None):
        original = self.g[sample, window]
        use = original < NA
        x = original.copy()
        masked = np.zeros_like(use)
        if mechanism is not None:
            scores = rng.uniform(0, 1, original.shape)
            mech = np.broadcast_to(mechanism, len(sample))
            is_block = mech == 3
            order = np.arange(scores.shape[1])
            center = rng.integers(0, np.sum(original != PAD, axis=1))
            scores[is_block] = -abs(order - center[is_block, None]) + .49 * scores[is_block]
            structured = mech == 4
            if structured.any():
                donor = rng.choice(self.training, size=int(structured.sum()))
                missing_template = self.g[donor, window[structured]] == NA
                propensity = self.site_missing[self.windows[window[structured]].clip(0)]
                scores[structured] += 1.1 * propensity + 2 * missing_template
            scores[~use] = -np.inf
            n = use.sum(axis=1)
            k = np.maximum(1, np.round(n * np.asarray(RATES)[mech]).astype(int))
            ranked = np.argsort(np.argsort(-scores, axis=1), axis=1)
            masked = (ranked < k[:, None]) & use
            x[masked] = MASK
        return x, original, masked

    def tensors(self, x, window, device):
        return torch.as_tensor(x, dtype=torch.long, device=device), {
            name: values[window].to(device) for name, values in self.features.items()
        }


def pairs(samples, windows):
    return np.repeat(samples, len(windows)), np.tile(windows, len(samples))


def batches(samples, windows, batch):
    for first in range(0, len(samples), batch):
        yield samples[first:first + batch], windows[first:first + batch]
