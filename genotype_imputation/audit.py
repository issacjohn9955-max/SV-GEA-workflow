"""Verify full-quality and frozen genotype inputs and stage per-chromosome arrays."""
import argparse
import csv
import hashlib
import itertools
import json
import re
import subprocess
from collections import Counter
from pathlib import Path

import numpy as np


def sha(path):
    with open(path, "rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def query(path, pattern):
    return subprocess.Popen(
        ["bcftools", "query", "-f", pattern, str(path)], stdout=subprocess.PIPE
    )


def samples(path):
    return subprocess.check_output(["bcftools", "query", "-l", str(path)], text=True).splitlines()


def read_table(path):
    with open(path) as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def alleles(raw, n):
    if len(raw) == 4 * n - 1:
        data = np.frombuffer(raw + b" ", dtype=np.uint8).reshape(n, 4)
        if np.isin(data[:, 1], [47, 124]).all():
            first = data[:, 0].astype(np.int16) - 48
            second = data[:, 2].astype(np.int16) - 48
            return first, second
    result = np.full((2, n), -3, dtype=np.int16)
    for index, value in enumerate(raw.split(b"\t")):
        parts = re.split(rb"[/|]", value)
        if len(parts) <= 2:
            for ploidy, allele in enumerate(parts):
                result[ploidy, index] = -2 if allele == b"." else int(allele)
    return result


def val(raw, n):
    fields = np.fromstring(raw.replace(b".", b"-1"), dtype=np.int32, sep="\t")
    if len(fields) != n:
        raise ValueError("Quality field width differs from frozen sample count")
    return fields


def write_chrom(output, chrom, meta, fields):
    array = {key: np.asarray(value) for key, value in fields.items()}
    np.savez_compressed(output / f"{chrom}.npz", **array)
    with (output / f"{chrom}.tsv").open("w") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["chrom", "pos", "end", "id", "ref", "alt"])
        writer.writerows(meta)
    missing = (array["a1"] < 0) | (array["a2"] < 0)
    high = (~missing) & (array["gq"] >= 20) & (array["dp"] >= 5)
    summary = {}
    for name, mask in [("observed", ~missing), ("missing", missing)]:
        selected = mask & (array["a2"] != -3)
        summary[f"{name}_DP_present"] = int(np.count_nonzero(selected & (array["dp"] >= 0)))
        summary[f"{name}_GQ_present"] = int(np.count_nonzero(selected & (array["gq"] >= 0)))
    print(f"audited {chrom}: {len(meta)} records", flush=True)
    return {
        "records": len(meta),
        "alt_vcf": sum(len(row[-1].split(",")) for row in meta if row[-1] != "."),
        "no_ALT_records": sum(row[-1] == "." for row in meta),
        "biallelic_records": sum("," not in row[-1] and row[-1] != "." for row in meta),
        "duplicate_positions_extra_records": len(meta) - len({row[1] for row in meta}),
        "observed_diploid": int((~missing).sum()),
        "partial_diploid": int(((array["a1"] >= 0) ^ (array["a2"] >= 0))[array["a2"] != -3].sum()),
        "missing_or_partial_diploid": int((missing & (array["a2"] != -3)).sum()),
        "haploid_or_other": int((array["a2"] == -3).sum()),
        "high_quality_diploid": int(high.sum()),
        **summary,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("panel", "full", "qc", "joint", "key", "fai", "jar", "output"):
        parser.add_argument(f"--{name}", type=Path, required=True)
    args = parser.parse_args()
    out = args.output
    out.mkdir(parents=True, exist_ok=True)
    files = {"bcf": args.panel / "genotypes.gt.bcf", "full": args.full, "qc": args.qc,
             "joint": args.joint, "key": args.key, "fai": args.fai, "beagle": args.jar}
    files.update({name: args.panel / name for name in
                  ["manifest.json", "genotypes.gt.bcf.csi", "samples.tsv", "environment.tsv", "groups.tsv"]})
    files.update({f"{name}_index": Path(str(files[name]) + ".tbi") for name in ["joint", "qc", "full"]})
    identity = read_table(args.key)
    sample_table = read_table(files["samples.tsv"])
    env = read_table(files["environment.tsv"])
    groups = read_table(files["groups.tsv"])
    anonymous = [row["sample"] for row in identity]
    if anonymous != samples(files["bcf"]) or anonymous != [row["sample"] for row in env]:
        raise ValueError("Pseudonymous sample order differs")
    raw_samples = samples(args.full)
    expected_raw = [row["id"] for row in identity]
    if len(anonymous) != len(set(anonymous)) or set(raw_samples) != set(expected_raw):
        raise ValueError("Invalid sample mapping")
    identity_order = [raw_samples.index(sample) for sample in expected_raw]
    n = len(anonymous)
    if [(r["sample"], r["group"]) for r in env] != [(r["sample"], r["group"]) for r in sample_table]:
        raise ValueError("Environment sample group mismatch")
    group_lookup = {r["group"]: r for r in groups}
    for row in env:
        group = group_lookup[row["group"]]
        if row["block"] != group["block"] or not np.allclose(
            [float(row[k]) for k in ("bio3", "bio15", "bio18", "wind", "srad", "lon", "lat")],
            [float(group[k]) for k in ("bio3", "bio15", "bio18", "wind", "srad", "lon", "lat")],
            atol=1e-8, rtol=5e-8,
        ):
            raise ValueError("Group-level environment mismatch")
    counts = Counter(row["group"] for row in env)
    if counts != {row["group"]: int(row["n_samples"]) for row in groups}:
        raise ValueError("Group count mismatch")

    quality = query(args.full, "%CHROM\t%POS\t%END\t%ID\t%REF\t%ALT[\t%GT][\t%DP][\t%GQ]\n")
    freeze = query(files["bcf"], "%CHROM\t%POS\t%END\t%ID\t%REF\t%ALT[\t%GT]\n")
    lengths = {row[0]: int(row[1]) for row in (s.split("\t") for s in args.fai.read_text().splitlines())}
    digest = hashlib.sha256()
    summary = {}
    current = None
    arrays = {key: [] for key in ("a1", "a2", "dp", "gq")}
    meta = []
    last_position, index = 0, 0
    for index, pair in enumerate(itertools.zip_longest(freeze.stdout, quality.stdout), start=1):
        left, right = pair
        if left is None or right is None:
            raise ValueError("Different record counts")
        digest.update(left)
        ls, rs = left.rstrip(b"\n").split(b"\t", 6), right.rstrip(b"\n").split(b"\t", 6)
        if ls[:6] != rs[:6]:
            raise ValueError(f"Site key mismatch at record {index}")
        gt_fields = rs[-1].split(b"\t", n)
        quality_fields = gt_fields.pop()
        raw_gt = b"\t".join(gt_fields[i] for i in identity_order)
        if ls[-1] != raw_gt:
            raise ValueError(f"GT mismatch at record {index}")
        chrom, pos, end, record, ref, alt = (x.decode() for x in ls[:6])
        if chrom != current:
            if current is not None:
                summary[current] = write_chrom(out, current, meta, arrays)
            if chrom in summary:
                raise ValueError("Chromosome is not contiguous")
            current, last_position = chrom, 0
            meta = []
            arrays = {key: [] for key in arrays}
        if not last_position <= int(pos) <= int(end) <= lengths[chrom]:
            raise ValueError(f"Unsorted or out-of-range site at record {index}")
        meta.append((chrom, pos, end, record, ref, alt))
        last_position = int(pos)
        a1, a2 = alleles(raw_gt, n)
        parts = quality_fields.split(b"\t")
        first, second = b"\t".join(parts[:n]), b"\t".join(parts[n:])
        arrays["a1"].append(a1)
        arrays["a2"].append(a2)
        arrays["dp"].append(val(first, n)[identity_order])
        arrays["gq"].append(val(second, n)[identity_order])
    if not index or quality.wait() != 0 or freeze.wait() != 0:
        raise ValueError("Incomplete input streams")
    summary[current] = write_chrom(out, current, meta, arrays)

    original = json.loads(files["manifest.json"].read_text())
    hashes = {k: {"bytes": path.stat().st_size, "sha256": sha(path)} for k, path in files.items()}
    if hashes["bcf"] != original["files"]["genotypes.gt.bcf"]:
        raise ValueError("Original panel checksum mismatch")
    original_gt = json.loads((args.panel / "genotype_validation.json").read_text())
    if digest.hexdigest() != original_gt["ordered_site_and_GT_stream_sha256"]:
        raise ValueError("Ordered GT digest differs from frozen receipt")
    qc_count, raw_count = len(samples(args.qc)), len(samples(args.joint))
    if index != original["records"] or qc_count != original["qc_retained_archive"]:
        raise ValueError("Different cohort dimensions")
    output = {"status": "PASS", "samples": n, "environment_groups": len(groups),
              "blocks": len({row["block"] for row in env}), "raw_joint_samples": raw_count,
              "qc_samples": qc_count, "records": index, "gt_fields_verified": index * n,
              "alt_vcf": sum(row["alt_vcf"] for row in summary.values()),
              "ordered_site_and_GT_stream_sha256": digest.hexdigest(), "inputs": hashes,
              "chromosomes": summary, "chromosome_lengths": {c: lengths[c] for c in summary},
              "truth_screen": {"min_DP": 5, "min_GQ": 20}}
    partial = out / "audit.json.partial"
    partial.write_text(json.dumps(output, indent=2) + "\n")
    partial.replace(out / "audit.json")


if __name__ == "__main__":
    main()
