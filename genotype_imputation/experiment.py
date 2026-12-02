"""Run a leakage-controlled SV-only Beagle masking experiment for one chromosome."""
import argparse
import gzip
import json
import os
import subprocess
from collections import Counter
from pathlib import Path

import numpy as np

from audit import read_table
from neighbors import local_genotype_probabilities


def sequence_change(ref, alt):
    """Return the literal sequence class and longest changed span after trimming."""
    if alt == "." or "," in alt or set((ref + alt).upper()) - set("ACGTN"):
        return "unresolved", 0
    left = 0
    while left < min(len(ref), len(alt)) and ref[left] == alt[left]:
        left += 1
    right = 0
    while right < min(len(ref), len(alt)) - left and ref[-1-right] == alt[-1-right]:
        right += 1
    r, a = len(ref) - left - right, len(alt) - left - right
    event = "insertion" if r == 0 else "deletion" if a == 0 else "replacement"
    return event, max(r, a)


def stage(audit, chrom):
    calls = np.load(audit / f"{chrom}.npz")
    sites = read_table(audit / f"{chrom}.tsv")
    a1, a2 = calls["a1"], calls["a2"]
    positions = np.array([int(row["pos"]) for row in sites])
    copies = Counter(positions)
    eligible = np.array([
        sequence_change(row["ref"], row["alt"])[1] >= 50 and copies[pos] == 1
        for row, pos in zip(sites, positions)
    ]) & (a2 != -3).all(axis=1) & (a1 <= 1).all(axis=1) & (a2 <= 1).all(axis=1)
    if not chrom.isdecimal():
        eligible[:] = False
    observed = (a1 >= 0) & (a2 >= 0)
    gt = np.where(observed, a1 + a2, -1).astype(np.int8)
    truth = observed & (calls["dp"] >= 5) & (calls["gq"] >= 20)
    return sites, positions, eligible, gt, truth


def build_mask(truth, gt, eligible, rate, seed, structured):
    rng = np.random.default_rng(seed)
    probability = rate
    if structured:
        missing = gt[eligible] < 0
        # Use missingness indicators only. Positive smoothing retains low-missingness strata.
        probability = (missing.mean(axis=0)[None, :] + .01) * (missing.mean(axis=1)[:, None] + .01)
        probability *= rate / probability[truth[eligible]].mean()
    mask = rng.random(truth[eligible].shape, dtype=np.float32) < probability
    mask_full = np.zeros_like(truth)
    mask_full[eligible] = mask & truth[eligible]
    return mask_full


def exclude_linked_truth(mask, gt, sample_ids, cluster_path):
    """Remove donor calls paired with held-out cells in near-identical profiles."""
    if not cluster_path:
        return mask.copy()
    indices = {sample: index for index, sample in enumerate(sample_ids)}
    clusters = {}
    for row in read_table(cluster_path):
        if float(row["discordance_rate"]) > .01:
            continue
        keys = [indices[row[name]] for name in ("sample_a", "sample_b")]
        members = set(keys)
        for key in keys:
            members.update(clusters.get(key, ()))
        for key in members:
            clusters[key] = members
    expanded = mask.copy()
    for members in set(map(frozenset, clusters.values())):
        ids = sorted(members)
        shared_mask = mask[:, ids].any(axis=1)
        expanded[:, ids] = shared_mask[:, None] & (gt[:, ids] >= 0)
    return expanded | mask


def training_vcf(path, chrom, sample_ids, positions, active, train, use_gl):
    # All labels A/C are local aliases for allele indices 0/1. No likelihoods or phase
    # from the source VCF enter the model. Beagle 4.1 receives flat synthetic likelihoods.
    labels = [b"./.", b"0/0", b"0/1", b"1/1"]
    if use_gl:
        labels = [b"./.:0,0,0", b"0/0:0,0,0", b"0/1:0,0,0", b"1/1:0,0,0"]
    with gzip.open(path, "wb", compresslevel=1) as stream:
        stream.write(f'##fileformat=VCFv4.2\n##contig=<ID={chrom}>\n'.encode())
        stream.write(b'##FORMAT=<ID=GT,Number=1,Type=String,Description="Training genotype">\n')
        if use_gl:
            stream.write(b'##FORMAT=<ID=GL,Number=G,Type=Float,Description="Flat synthetic likelihood">\n')
        stream.write(("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" +
                      "\t".join(sample_ids) + "\n").encode())
        fmt = "GT:GL" if use_gl else "GT"
        for marker in active:
            stream.write(f"{chrom}\t{positions[marker]}\tR{marker + 1}\tA\tC\t.\t.\t.\t{fmt}\t".encode())
            stream.write(b"\t".join(labels[g + 1] for g in train[marker]) + b"\n")


def read_prediction(path, chrom, sample_ids, positions, active, train):
    gt = np.full_like(train, -1)
    probability = np.full(train.shape + (3,), np.nan, dtype=np.float32)
    seen = set()
    with gzip.open(path, "rb") as stream:
        for line in stream:
            if line.startswith(b"##"):
                continue
            if line.startswith(b"#CHROM"):
                if line.decode().rstrip().split("\t")[9:] != sample_ids:
                    raise ValueError("Prediction sample order differs")
                continue
            fields = line.rstrip().split(b"\t")
            marker = int(fields[2][1:]) - 1
            if marker not in active or marker in seen:
                raise ValueError(f"Unexpected or duplicate marker {marker}")
            if fields[:5] != [chrom.encode(), str(positions[marker]).encode(),
                              f"R{marker + 1}".encode(), b"A", b"C"]:
                raise ValueError(f"Marker mapping differs at {marker}")
            seen.add(marker)
            formats = fields[8].split(b":")
            gt_col = formats.index(b"GT")
            gp_col = formats.index(b"GP") if b"GP" in formats else None
            for i, entry in enumerate(fields[9:]):
                values = entry.split(b":")
                call = values[gt_col]
                if len(call) == 3 and call[0] in (48, 49) and call[2] in (48, 49):
                    gt[marker, i] = call[0] + call[2] - 96
                if gp_col is not None and train[marker, i] < 0 and values[gp_col] != b".":
                    gp = np.fromstring(values[gp_col], sep=",")
                    if gp.size != 3 or np.any(gp < 0) or not 0.984 <= gp.sum() <= 1.016:
                        raise ValueError(f"Invalid probabilities at marker {marker}")
                    probability[marker, i] = gp / gp.sum()
    if seen != active:
        raise ValueError(f"Incomplete prediction file, {len(seen)}/{len(active)} loci")
    known = (train >= 0) & np.isin(np.arange(train.shape[0]), list(active))[:, None]
    if np.any(gt[known] != train[known]):
        raise ValueError("Beagle altered an observed GT in the compatible representation")
    return gt, probability


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--audit", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--samples", type=Path, required=True)
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--chrom", required=True)
    parser.add_argument("--model", choices=["5.5", "4.1", "neighbor"], required=True)
    parser.add_argument("--rate", type=float, required=True)
    parser.add_argument("--map-rate", type=float, default=1)
    parser.add_argument("--seed", type=int, required=True)
    parser.add_argument("--threads", type=int, required=True)
    parser.add_argument("--structured", action="store_true")
    parser.add_argument("--clusters", type=Path)
    args = parser.parse_args()

    sites, positions, eligible, gt, truth = stage(args.audit, args.chrom)
    sample_ids = [row["sample"] for row in read_table(args.samples)]
    run = args.output
    run.mkdir(parents=True, exist_ok=True)
    if (run / "complete.json").is_file():
        return
    use_gl = args.model == "4.1"
    mask = build_mask(truth, gt, eligible, args.rate, args.seed, args.structured)
    training_mask = exclude_linked_truth(mask, gt, sample_ids, args.clusters)
    train = gt.copy()
    train[training_mask] = -1
    if np.any(train[mask] >= 0):
        raise ValueError("Training matrix contains held-out GT")
    observed = train >= 0
    ac = np.maximum(train, 0).sum(axis=1)
    an = observed.sum(axis=1) * 2
    active = np.flatnonzero(eligible & (ac > 0) & (ac < an))
    if len(active) < 2:
        raise ValueError("Too few training markers")
    if args.model == "neighbor":
        predicted, gp = local_genotype_probabilities(train, active, positions, mask)
    else:
        input_vcf = run / "train.vcf.gz"
        training_vcf(input_vcf, args.chrom, sample_ids, positions, active, train, use_gl)
        map_file = run / "map.txt"
        map_file.write_text("".join(
            f"{args.chrom}\tR{i + 1}\t{positions[i] * args.map_rate / 1e6:.9f}\t{positions[i]}\n"
            for i in active
        ))
        prediction = run / "beagle.vcf.gz"
        cmd = [
            "java", f"-XX:ActiveProcessorCount={args.threads}", "-Xmx8g", "-jar", str(args.jar),
            f'{"gtgl" if use_gl else "gt"}={input_vcf}', f"out={run / 'beagle'}", f"map={map_file}",
            f"nthreads={args.threads}", f"seed={args.seed}", "impute=false",
        ]
        (run / "command.json").write_text(json.dumps(cmd, indent=2) + "\n")
        subprocess.run(cmd, check=True)
        predicted, gp = read_prediction(prediction, args.chrom, sample_ids, positions, set(active), train)
    modal = np.stack([(train == g).sum(axis=1) for g in (0, 1, 2)]).argmax(axis=0)
    freq = np.divide(ac, an, out=np.full(ac.shape, np.nan), where=an > 0)
    ivar, ind = np.where(mask)
    prediction_payload = dict(
        variant=ivar, individual=ind, truth=gt[ivar, ind], predicted=predicted[ivar, ind],
        gp=gp[ivar, ind], baseline=modal[ivar], freq=freq[ivar], marker_missing=(gt < 0).mean(axis=1)[ivar],
    )
    temporary = run / "evaluation.partial.npz"
    np.savez_compressed(temporary, **prediction_payload)
    os.replace(temporary, run / "evaluation.npz")
    receipt = dict(chrom=args.chrom, model=args.model, seed=args.seed, rate=args.rate,
                   structured=args.structured, map_rate=args.map_rate, compatible=int(eligible.sum()),
                   active=len(active), masked=len(ivar), returned=int((predicted[mask] >= 0).sum()),
                   with_gp=int(np.isfinite(gp[mask]).all(axis=1).sum()),
                   related_calls_masked=int(training_mask.sum() - mask.sum()))
    partial = run / "complete.json.partial"
    partial.write_text(json.dumps(receipt, indent=2) + "\n")
    partial.replace(run / "complete.json")
    print(receipt, flush=True)


if __name__ == "__main__":
    main()
