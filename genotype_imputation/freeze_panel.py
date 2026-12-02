"""Make a selective imputation panel and verify all original GT and keys."""
import argparse
import json
import os
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

from audit import read_table, samples, sha
from experiment import exclude_linked_truth, stage
from neighbors import local_genotype_probabilities
from validation_gate import pass_cell


def predict_chrom(chrom, rule, args, ids, store):
    output = store / f"{chrom}.npz"
    if output.exists():
        with np.load(output) as saved:
            if saved["selected_variant"].size == saved["selected_sample"].size == saved["selected_gt"].size:
                return
        raise ValueError(f"Malformed prediction checkpoint: {chrom}")

    _, positions, eligible, gt, _ = stage(args.audit, chrom)
    orig = np.load(args.audit / f"{chrom}.npz")
    targets = eligible[:, None] & (orig["a1"] == -2) & (orig["a2"] == -2)
    vi, si = np.nonzero(targets)
    train = gt.copy()
    train[exclude_linked_truth(targets, gt, ids, args.clusters)] = -1
    an = (train >= 0).sum(axis=1) * 2
    count = np.maximum(train, 0).sum(axis=1)
    af = np.divide(count, an, out=np.full(len(count), np.nan), where=an > 0)
    active = np.flatnonzero(eligible & (count > 0) & (count < an))
    pred, gp = local_genotype_probabilities(train, active, positions, targets)
    gp = gp[vi, si]
    dosage = gp[:, 1] + 2 * gp[:, 2]
    called = pred[vi, si]
    miss = (gt < 0).mean(axis=1)
    allowed = [] if not rule.get("pass") else [x for x in range(3) if x not in rule["blocked_genotypes"]]
    accept = pass_cell(gp, af[vi], miss[vi]) & np.isin(called, allowed)
    partial = store / f"{chrom}.partial.npz"
    np.savez_compressed(partial, target_variant=vi, target_sample=si, gp=gp, ds=dosage,
                        candidate_gt=called, selected_variant=vi[accept], selected_sample=si[accept],
                        selected_gt=called[accept], accepted=accept)
    os.replace(partial, output)
    print(f"Chromosome {chrom}: {accept.sum()} accepted / {len(vi)} predictions targeted", flush=True)


def write_bcf(path, out, store):
    original = subprocess.Popen(["bcftools", "view", "-Ov", "--no-version", str(path)], stdout=subprocess.PIPE)
    writer = subprocess.Popen(["bcftools", "view", "--threads", "4", "-Ob", "--no-version",
                               "-o", str(out)], stdin=subprocess.PIPE)
    current = None
    labels = [b"0/0", b"0/1", b"1/1"]
    for line in original.stdout:
        if line.startswith(b"#CHROM"):
            writer.stdin.write(b'##FORMAT=<ID=GS,Number=1,Type=Integer,Description="0=unresolved,1=original observed,2=SV donor imputed">\n')
        if line.startswith(b"#"):
            writer.stdin.write(line)
            continue
        f = line.rstrip(b"\n").split(b"\t")
        chrom = f[0].decode()
        if current != chrom:
            current = chrom
            ref = np.load(store / f"{current}.npz")
            site = 0
            edits = {}
            for vi, si, gt in zip(ref["selected_variant"], ref["selected_sample"], ref["selected_gt"]):
                edits.setdefault(vi, {})[si] = gt
        if f[8] != b"GT":
            raise ValueError("Original BCF has unexpected FORMAT")
        f[8] = b"GT:GS"
        replacements = edits.get(site, {})
        for i, gt in enumerate(f[9:]):
            if i in replacements:
                if gt not in (b"./.", b".|."):
                    raise ValueError("Imputation attempted to overwrite an original non-missing allele")
                f[i + 9] = labels[replacements[i]] + b":2"
            else:
                f[i + 9] = gt + (b":0" if b"." in gt else b":1")
        writer.stdin.write(b"\t".join(f) + b"\n")
        site += 1
    writer.stdin.close()
    if original.wait() or writer.wait():
        raise ValueError("BCF conversion failed")


def verify_bcf(original, converted, ids, store):
    assert samples(original) == samples(converted) == ids
    fmt = r"%CHROM\t%POS\t%ID\t%REF\t%ALT\t%END"
    old = subprocess.Popen(["bcftools", "query", "-f", fmt + r"[\t%GT]\n", str(original)], stdout=subprocess.PIPE)
    new = subprocess.Popen(["bcftools", "query", "-f", fmt + r"[\t%GT:%GS]\n", str(converted)], stdout=subprocess.PIPE)
    current = None
    report = {}
    for line in old.stdout:
        a, b = line.rstrip(b"\n").split(b"\t"), new.stdout.readline().rstrip(b"\n").split(b"\t")
        if a[:6] != b[:6] or len(a) != len(b):
            raise ValueError("Source key or sample count changed")
        chrom = a[0].decode()
        if chrom != current:
            current = chrom
            edits = np.load(store / f"{chrom}.npz")
            expected_sites = edits["selected_variant"]
            expected_samples = edits["selected_sample"]
            expected_gts = edits["selected_gt"]
            cursor, site = 0, 0
            report[chrom] = {"preserved": 0, "imputed": 0, "unresolved": 0, "records": 0}
        for i, (before, tagged) in enumerate(zip(a[6:], b[6:])):
            after, origin = tagged.split(b":")
            if origin == b"2":
                if (cursor >= len(expected_gts) or site != expected_sites[cursor]
                    or i != expected_samples[cursor] or after != (b"0/0", b"0/1", b"1/1")[expected_gts[cursor]]
                    or before not in (b"./.", b".|.")):
                    raise ValueError("Incorrect imputation inverse mapping")
                report[chrom]["imputed"] += 1
                cursor += 1
            elif after != before or origin != (b"0" if b"." in before else b"1"):
                raise ValueError("Original GT or source flag differs")
            else:
                report[chrom]["unresolved" if origin == b"0" else "preserved"] += 1
        site += 1
        report[chrom]["records"] += 1
    if new.stdout.readline() or new.wait() or old.wait():
        raise ValueError("Record count mismatch")
    total = sum(row["imputed"] for row in report.values())
    if total != sum(np.load(p)["selected_gt"].size for p in store.glob("*.npz")):
        raise ValueError("Accepted count as written differs from validated sidecars")
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("audit", "panel", "clusters", "validation", "output"):
        parser.add_argument(f"--{name}", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=8)
    args = parser.parse_args()
    out = args.output
    out.mkdir(parents=True, exist_ok=True)
    manifest = out / "manifest.json"
    if manifest.is_file():
        receipt = json.loads(manifest.read_text())
        if receipt["independent_gate_sha256"] != sha(args.validation):
            raise ValueError("Validation changed after the derived panel was verified")
        for name, expected in receipt["files"].items():
            artifact = out / name
            if artifact.stat().st_size != expected["bytes"] or sha(artifact) != expected["sha256"]:
                raise ValueError(f"Verified artifact changed: {name}")
        return
    store = out / "predictions"
    store.mkdir(exist_ok=True)
    audit = json.loads((args.audit / "audit.json").read_text())
    gate = json.loads(args.validation.read_text())
    ids = [row["sample"] for row in read_table(args.panel / "samples.tsv")]
    original = args.panel / "genotypes.gt.bcf"
    provenance = {
        "bcf": sha(original), "validation": sha(args.validation),
        "sample_clusters": sha(args.clusters), "audit": sha(args.audit / "audit.json"),
    }
    fingerprint = out / "fingerprint.json"
    if fingerprint.exists() and json.loads(fingerprint.read_text()) != provenance:
        raise ValueError("Inputs changed after prediction checkpoints were written")
    fingerprint.write_text(json.dumps(provenance, indent=2) + "\n")
    if provenance["bcf"] != audit["inputs"]["bcf"]["sha256"]:
        raise ValueError("Original BCF identity differs")
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        list(pool.map(lambda p: predict_chrom(p, gate["chromosomes"].get(p, {}), args, ids, store),
                      audit["chromosomes"]))
    partial = out / "genotypes.partial.bcf"
    bcf = out / "genotypes.gt.bcf"
    write_bcf(original, partial, store)
    verified = verify_bcf(original, partial, ids, store)
    os.replace(partial, bcf)
    subprocess.run(["bcftools", "index", "-f", str(bcf)], check=True)
    if int(subprocess.check_output(["bcftools", "index", "-n", str(bcf)])) != audit["records"]:
        raise ValueError("Index record count differs")
    counts = {field: sum(v[field] for v in verified.values()) for field in
              ("records", "imputed", "preserved", "unresolved")}
    if not counts["imputed"] or counts["imputed"] + counts["preserved"] + counts["unresolved"] != audit["gt_fields_verified"]:
        raise ValueError("No accepted imputation calls, or genotype statuses do not reconcile")
    receipt = {
        "status": "VERIFIED_SELECTIVE_IMPUTATION",
        "panel_id": "chicken_sv_gea_1505_sv_only_imputed_v1",
        "source_sha256": audit["inputs"]["bcf"]["sha256"],
        "independent_gate_sha256": sha(args.validation),
        "probability_source": "distance-weighted donor genotype composition",
        "analysis_encoding": "discrete observed and selectively accepted GT",
        "samples": len(ids), **counts, "chromosomes": verified,
        "files": {str(p.relative_to(out)): {"bytes": p.stat().st_size, "sha256": sha(p)}
                  for p in [bcf, bcf.with_suffix(".bcf.csi"), *sorted(store.glob("*.npz"))]},
    }
    tmp = out / "manifest.json.partial"
    tmp.write_text(json.dumps(receipt, indent=2) + "\n")
    tmp.replace(manifest)
    print(receipt["panel_id"], counts, flush=True)


if __name__ == "__main__":
    main()
