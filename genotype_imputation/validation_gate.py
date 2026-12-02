"""Apply the preselected selective-call rule to independent validation runs."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np

from audit import read_table
from metrics import metrics

RULE = {"min_donor_probability": .90, "min_training_maf": .05, "max_marker_missing": .20}
MIN_EVALUATED_CALLS = 300
MIN_EXACT_CONCORDANCE = .95
MIN_NRC = .80
MIN_CLASS_PRECISION = .90


def pass_cell(probability, af, missing):
    score = np.max(probability, axis=-1)
    return (
        (score >= RULE["min_donor_probability"])
        & (np.minimum(af, 1 - af) >= RULE["min_training_maf"])
        & (missing <= RULE["max_marker_missing"])
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("jobs", "results", "output"):
        parser.add_argument(f"--{key}", type=Path, required=True)
    args = parser.parse_args()
    res = {}
    rows = []
    for row in read_table(args.jobs):
        directory = args.results / row["job"]
        if not (directory / "complete.json").exists():
            raise SystemExit(f"Awaiting completed independent holdout {row['job']}")
        data = np.load(directory / "evaluation.npz")
        t, g, i, p, af, miss = (data[k] for k in ("truth", "predicted", "variant", "gp", "freq", "marker_missing"))
        accepted = pass_cell(p, af, miss)
        accepted_gt = np.where(accepted, g, -1)
        m = metrics(t, accepted_gt, p[:,1] + 2*p[:,2], i, int(i.max()+1))
        reasons = []
        if m["n_returned"] < MIN_EVALUATED_CALLS:
            reasons.append("small_accepted_denominator")
        if not m["concordance_called"] >= MIN_EXACT_CONCORDANCE:
            reasons.append("exact_concordance")
        if not m["nrc_called"] >= MIN_NRC:
            reasons.append("nonreference_concordance")
        blocked_gt = []
        for k in range(3):
            called = int((accepted_gt == k).sum())
            precision = float((t[accepted_gt == k] == k).mean()) if called else float("nan")
            m[f"GP_screen_pred_{k}"] = called
            m[f"GP_screen_pred_{k}_precision"] = precision
            if called < 100 or not precision >= MIN_CLASS_PRECISION:
                blocked_gt.append(k)
        eligible = not reasons and len(blocked_gt) < 3
        res[row["chrom"]] = {"pass": eligible, "blocked_genotypes": blocked_gt, "reasons": reasons}
        rows.append(dict(chrom=row["chrom"], genome_call_gate=eligible,
                         blocked_genotypes=",".join(str(x) for x in blocked_gt), **m))
    with args.output.with_suffix(".tsv").open("w") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    receipt = dict(rule=RULE, minimum_calls=MIN_EVALUATED_CALLS,
                   min_concordance=MIN_EXACT_CONCORDANCE, min_nrc=MIN_NRC,
                   min_class_precision=MIN_CLASS_PRECISION, min_class_predictions=100,
                   n_passing_chromosomes=sum(row["pass"] for row in res.values()), chromosomes=res)
    args.output.write_text(json.dumps(receipt, indent=2) + "\n")
    print(f'{receipt["n_passing_chromosomes"]}/{len(res)} chromosomes passed the selective rule')


if __name__ == "__main__":
    main()
