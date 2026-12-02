"""Summarize original SVs and screen for near-identical sample profiles from autosomal SVs."""
import argparse
import csv
import json
from collections import Counter
from pathlib import Path

import numpy as np

from audit import read_table
from experiment import stage


def pair_counts(gt):
    observed = (gt >= 0).astype(np.float32)
    overlap = observed.T @ observed
    exact = np.zeros_like(overlap)
    for genotype in (0, 1, 2):
        indicator = (gt == genotype).astype(np.float32)
        exact += indicator.T @ indicator
    return overlap, overlap - exact


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("audit", "output", "samples"):
        parser.add_argument(f"--{key}", type=Path, required=True)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    audit = json.loads((args.audit / "audit.json").read_text())
    records, selected = [], []
    rng = np.random.default_rng(410593)
    alt, variable, invalid_calls, duplicate_site_keys = 0, 0, 0, 0
    totals = Counter()
    for chrom, summary in audit["chromosomes"].items():
        calls = np.load(args.audit / f"{chrom}.npz")
        a1, a2 = calls["a1"], calls["a2"]
        sites, positions, eligible, gt, truth = stage(args.audit, chrom)
        missing = (a1 < 0) | ((a2 < 0) & (a2 != -3))
        totals["all_GT_complete"] += int((~missing).sum())
        totals["all_GT_missing_or_partial"] += int(missing.sum())
        totals["eligible_records"] += int(eligible.sum())
        totals["eligible_GT_missing_or_partial"] += int(missing[eligible].sum())
        totals["eligible_complete_GT"] += int((~missing[eligible]).sum())
        totals["eligible_truth_GT"] += int(truth[eligible].sum())
        n_alts_by_site = np.array([0 if s["alt"] == "." else len(s["alt"].split(",")) for s in sites])
        alt += int(n_alts_by_site.sum())
        invalid_calls += int(((a1 > n_alts_by_site[:, None]) | (a2 > n_alts_by_site[:, None])).sum())
        duplicate_site_keys += len(sites) - len({(s["pos"], s["id"], s["ref"], s["alt"]) for s in sites})
        for index, n_alt in enumerate(n_alts_by_site):
            observed = ~missing[index]
            for allele in range(1, n_alt + 1):
                dos = ((a1[index, observed] == allele).astype(np.int8) +
                       (a2[index, observed] == allele).astype(np.int8))
                dos *= np.where(a2[index, observed] == -3, 2, 1).astype(np.int8)
                variable += int(dos.size > 0 and dos.min() != dos.max())

        af = np.divide(np.maximum(gt, 0).sum(axis=1), 2 * (gt >= 0).sum(axis=1),
                       where=(gt >= 0).any(axis=1), out=np.zeros(len(gt)))
        maf = np.minimum(af, 1-af)
        chosen = np.flatnonzero(eligible & (maf >= .10) & ((gt >= 0).mean(axis=1) >= .97))
        # Limit linkage redundancy by taking at most one marker per physical 100-kb interval.
        shuffled = rng.permutation(chosen)
        _, representatives = np.unique(positions[shuffled] // 100_000, return_index=True)
        selected.append(gt[shuffled[representatives]])
        active = eligible & (maf > 0)
        adjacent = np.flatnonzero(active)[np.argsort(positions[active], kind="stable")]
        ld = []
        for first, second in zip(adjacent[:-1], adjacent[1:]):
            if positions[second] - positions[first] > 100_000:
                continue
            both = (gt[first] >= 0) & (gt[second] >= 0)
            if both.sum() >= 30 and np.ptp(gt[first, both]) and np.ptp(gt[second, both]):
                ld.append(np.corrcoef(gt[first, both], gt[second, both])[0, 1]**2)
        records.append(dict(chrom=chrom, length_bp=audit["chromosome_lengths"][chrom],
                            eligible=int(eligible.sum()), n_variable_eligible=int(active.sum()),
                            alt_count=int(n_alts_by_site.sum()), n_no_alt=int((n_alts_by_site == 0).sum()),
                            n_multiallelic=int((n_alts_by_site > 1).sum()),
                            missing_rate=float(missing.mean()), eligible_missing_rate=float(missing[eligible].mean()) if eligible.any() else None,
                            marker_density_per_Mb=eligible.sum() * 1e6 / audit["chromosome_lengths"][chrom],
                            common_fraction=float((maf[eligible] >= .05).mean()) if eligible.any() else None,
                            adjacent_pair_r2_median=float(np.median(ld)) if ld else None,
                            adjacent_r2_pairs=len(ld), **summary))
    if invalid_calls or duplicate_site_keys:
        raise ValueError("Original panel contains an invalid allele index or ambiguous complete key")
    markers = np.concatenate(selected)
    overlap, differences = pair_counts(markers)
    eligible_pairs = np.triu(overlap >= 300, k=1)
    distances = np.where(eligible_pairs, differences / np.maximum(overlap, 1), np.inf)
    i, j = np.where(distances <= .05)
    ids = [r["sample"] for r in read_table(args.samples)]
    with (args.output / "sample_similarity.tsv").open("w") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["sample_a", "sample_b", "joint_called", "discordant", "discordance_rate"])
        writer.writerows((ids[x], ids[y], int(overlap[x,y]), int(differences[x,y]), float(distances[x,y]))
                         for x,y in zip(i,j))
    with (args.output / "chromosome_summary.tsv").open("w") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(records[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(records)
    report = dict(
        records=audit["records"], alt_columns=alt, historical_variable_columns=variable,
        chromosomes=len(records), invalid_allele_indices=invalid_calls, duplicate_site_keys=duplicate_site_keys,
        n_duplicate_screen_markers=len(markers), n_eligible_pairs=int(eligible_pairs.sum()),
        n_pairs_0_5pct_discordance=int((distances <= .005).sum()), n_pairs_1pct_discordance=int((distances <= .01).sum()),
        n_pairs_5pct_discordance=len(i), minimum_pair_discordance=float(np.min(distances)), **totals,
    )
    temporary = args.output / "summary.json.partial"
    temporary.write_text(json.dumps(report, indent=2) + "\n")
    temporary.replace(args.output / "summary.json")
    print(report, flush=True)


if __name__ == "__main__":
    main()
