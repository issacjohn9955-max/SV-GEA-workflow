"""Estimate GT class probabilities from nearby observed SV genotypes."""
import numpy as np


def local_genotype_probabilities(train, active, positions, call_targets):
    """Estimate G(0/0, 0/1, 1/1) among matched local donors for each target call.

    Work in physically local windows of 32 consecutive output sites. Compute
    pairwise mean squared dosage distance across up to 96 markers, limiting
    comparisons to observed pairs. Match on training SVs alone.
    """
    probabilities = np.full(train.shape + (3,), np.nan, dtype=np.float32)
    result = np.full_like(train, -1)
    for start in range(0, len(active), 32):
        output = active[start:start + 32]
        predictors = active[max(start-32,0):start+64]
        midpoint = np.median(positions[output])
        predictors = predictors[np.abs(positions[predictors] - midpoint) <= 1_000_000]
        if len(predictors) < 12:
            continue
        gt = train[predictors].T
        known = (gt >= 0).astype(np.float32)
        x = np.maximum(gt, 0).astype(np.float32)
        squares = x * x
        shared = known @ known.T
        cross = squares @ known.T
        distance = np.maximum(cross + cross.T - 2 * (x @ x.T), 0)
        useful = shared >= max(8, len(predictors) // 3)
        distance = np.divide(distance, shared, out=np.full_like(distance, np.inf), where=useful)
        np.fill_diagonal(distance, np.inf)
        closest = np.argpartition(distance, kth=63, axis=1)[:, :64]
        neighbor_distance = np.take_along_axis(distance, closest, axis=1)

        for marker in output:
            samples = np.flatnonzero(call_targets[marker])
            if not len(samples):
                continue
            genotype = train[marker, closest[samples]]
            pair_distance = neighbor_distance[samples]
            usable = (genotype >= 0) & np.isfinite(pair_distance)
            pair_distance = np.where(usable, pair_distance, np.inf)
            minimum = pair_distance.min(axis=1)
            valid = (usable.sum(axis=1) >= 12) & np.isfinite(minimum)
            centered = pair_distance - np.where(valid, minimum, 0)[:, None]
            weights = np.where(usable, np.exp(-centered / .04), 0)
            weighted_count = np.stack([(weights * (genotype == g)).sum(axis=1) for g in range(3)], axis=1)
            prior = np.array([(train[marker] == g).sum() for g in range(3)])
            prior = (prior + 1) / (prior.sum() + 3)
            posterior = weighted_count + 0.5 * prior[None, :]
            posterior /= posterior.sum(axis=1, keepdims=True)
            probabilities[marker, samples[valid]] = posterior[valid]
            result[marker, samples[valid]] = posterior[valid].argmax(axis=1)
    return result, probabilities
