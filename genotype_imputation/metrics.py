"""Calculate masked-cell accuracy, coverage, calibration and marker-level dosage r²."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np

from audit import read_table
from experiment import sequence_change


def divide(a, b):
    return float(a / b) if b else float("nan")


def marker_r2(marker, truth, dose, n_markers):
    def sums(weights=None):
        return np.bincount(marker, weights=weights, minlength=n_markers)

    n, st, sd = sums(), sums(truth), sums(dose)
    vt = n * sums(truth**2) - st**2
    vd = n * sums(dose**2) - sd**2
    covariance = n * sums(truth * dose) - st * sd
    valid = (n >= 3) & (vt > 1e-10) & (vd > 1e-10)
    values = np.full(n_markers, np.nan)
    values[valid] = np.clip(covariance[valid]**2 / (vt[valid] * vd[valid]), 0, 1)
    return values


def metrics(truth, predicted, dose, marker, n_markers):
    # Column 3 is abstention. Uncalled ALT truth is counted as a false negative.
    called = predicted >= 0
    n = len(truth)
    counts = np.bincount(4 * truth + np.where(called, predicted, 3), minlength=12).reshape(3, 4)
    correct = np.trace(counts[:, :3])
    nonref_calls = counts[:, 1:3].sum()
    nonref_truth = counts[1:, :].sum()
    true_positive = counts[1:, 1:3].sum()
    exact_nonref = counts[1, 1] + counts[2, 2]
    nonref_union_called = counts[:, :3].sum() - counts[0, 0]
    ds_valid = called & np.isfinite(dose)
    ds_err = dose[ds_valid] - truth[ds_valid]
    r2 = marker_r2(marker[ds_valid], truth[ds_valid].astype(float), dose[ds_valid], n_markers)
    finite_r2 = r2[np.isfinite(r2)]
    return {
        "n_masked": n,
        "n_returned": int(called.sum()),
        "n_truth_alt": int(nonref_truth),
        "n_called_alt": int(nonref_calls),
        "coverage": divide(called.sum(), n),
        "concordance_all": divide(correct, n),
        "concordance_called": divide(correct, called.sum()),
        "nrc_all": divide(exact_nonref, n - counts[0, 0] - counts[0, 3]),
        "nrc_called": divide(exact_nonref, nonref_union_called),
        "alt_precision": divide(true_positive, nonref_calls),
        "alt_recall_all": divide(true_positive, nonref_truth),
        "alt_f1_all": divide(2 * true_positive, nonref_calls + nonref_truth),
        "alt_f1_called": divide(2 * true_positive, nonref_calls + counts[1:, :3].sum()),
        "exact_alt_f1_all": divide(2 * exact_nonref, nonref_calls + nonref_truth),
        "exact_alt_f1_called": divide(2 * exact_nonref, nonref_calls + counts[1:, :3].sum()),
        "recall_00_all": divide(counts[0, 0], counts[0, :].sum()),
        "recall_01_all": divide(counts[1, 1], counts[1, :].sum()),
        "recall_11_all": divide(counts[2, 2], counts[2, :].sum()),
        "recall_00_called": divide(counts[0, 0], counts[0, :3].sum()),
        "recall_01_called": divide(counts[1, 1], counts[1, :3].sum()),
        "recall_11_called": divide(counts[2, 2], counts[2, :3].sum()),
        "rmse_called": np.sqrt(np.mean(ds_err**2)) if ds_err.size else float("nan"),
        "mae_called": np.mean(np.abs(ds_err)) if ds_err.size else float("nan"),
        "af_bias_called": np.mean(ds_err) / 2 if ds_err.size else float("nan"),
        "n_marker_r2_estimable": len(finite_r2),
        "n_marker_with_mask": len(np.unique(marker)),
        "marker_r2_median": np.median(finite_r2) if finite_r2.size else float("nan"),
        **{f"truth_{i}_pred_{j}": int(counts[i, j]) for i in range(3) for j in range(4)},
    }


def bins(values, edges):
    labels = np.array([f"[{lo:g},{hi:g})" for lo, hi in zip(edges, edges[1:])] + ["unknown"])
    index = np.searchsorted(edges, values, side="right") - 1
    index[(index < 0) | (index >= len(edges) - 1)] = len(edges) - 1
    return labels[index]


def report(run, audit, metadata):
    cfg = json.loads((run / "complete.json").read_text())
    cfg.setdefault("related_calls_masked", 0)
    source = np.load(run / "evaluation.npz")
    truth, pred, idx, gp = (source[k] for k in ("truth", "predicted", "variant", "gp"))
    n = len(truth)
    sites = read_table(audit / f'{cfg["chrom"]}.tsv')
    event, span = zip(*(sequence_change(row["ref"], row["alt"]) for row in sites))
    af = source["freq"]
    dimensions = {"all": np.full(n, "all"), "allele_frequency": bins(np.minimum(af, 1-af), [0,.01,.05,.10,.25,.501]),
                  "sequence_class": np.asarray(event)[idx],
                  "sequence_span": bins(np.asarray(span)[idx], [50,100,500,1000,5000,100000,float("inf")]),
                  "marker_missingness": bins(source["marker_missing"], [0,.01,.03,.10,.25,1.001])}
    for key, values in metadata.items():
        dimensions[key] = values[source["individual"]]
    gp_valid = np.isfinite(gp).all(axis=1) & (pred >= 0)
    posterior = np.full(n, np.nan)
    posterior[gp_valid] = gp[gp_valid, pred[gp_valid]]
    ds = np.where(gp_valid, gp[:, 1] + 2 * gp[:, 2], pred)
    configurations = [("beagle_all", pred, ds), ("modal_GT", source["baseline"], source["baseline"])]
    threshold_values = (.50, .70, .80, .90, .95, .97, .99)
    if gp_valid.any():
        configurations.extend((f"gp_{value:.2f}", np.where(posterior >= value, pred, -1), ds)
                              for value in threshold_values)
        dimensions["confidence"] = bins(posterior, [0,.5,.6,.7,.8,.9,.95,.97,.99,1.001])

    for name, predictions, dose in configurations:
        for dimension, labels in dimensions.items():
            if dimension == "confidence" and name != "beagle_all":
                continue
            for group in np.unique(labels):
                selected = labels == group
                row = metrics(truth[selected], predictions[selected], dose[selected], idx[selected], len(sites))
                if dimension == "confidence" and group != "unknown":
                    row["average_gp"] = float(np.mean(posterior[selected]))
                else:
                    row["average_gp"] = float("nan")
                yield dict(job=run.name, **cfg, method=name, dimension=dimension, stratum=group, **row)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("audit", "results", "output", "samples"):
        parser.add_argument(f"--{key}", type=Path, required=True)
    parser.add_argument("--classification", type=Path)
    args = parser.parse_args()
    samples = read_table(args.samples)
    metadata = {"environment_group": np.array([row["group"] for row in samples])}
    if args.classification:
        category = {row["sample"]: row for row in read_table(args.classification)}
        for key in ("population_category", "normalized_breed"):
            metadata[key] = np.array([category.get(row["sample"], {}).get(key, "unassigned") for row in samples])
    all_rows = (
        row for receipt in sorted(args.results.rglob("complete.json"))
        for row in report(receipt.parent, args.audit, metadata)
    )
    first = next(all_rows, None)
    if first is None:
        raise SystemExit("No completed validation jobs")
    temporary = args.output.with_suffix(".partial")
    with temporary.open("w") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(first), delimiter="\t")
        writer.writeheader()
        writer.writerow(first)
        writer.writerows(all_rows)
    temporary.replace(args.output)


if __name__ == "__main__":
    main()
