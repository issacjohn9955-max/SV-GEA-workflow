"""Prepare legacy complete-case inputs or run locus-wise inference diagnostics."""
import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
from prepare import write_diagnostics, make_group_frequencies, query_bcf


def main():
    args_list = sys.argv[1:]
    if args_list[:1] == ["locus-wise"]:
        sys.path.insert(0, str(REPO))
        from locus_inference.scan import main as locuswise_main
        locuswise_main(args_list[1:])
        return
    parser = argparse.ArgumentParser(
        description=__doc__,
        epilog="Use 'locus-wise --help' for candidate tests that retain partially called ALT features.",
    )
    for key in ("panel", "pca", "metadata", "output"):
        parser.add_argument(f"--{key}", type=Path, required=True)
    args = parser.parse_args()
    out = args.output
    out.mkdir(parents=True, exist_ok=True)
    complete = out / "complete.json"
    if complete.is_file():
        return
    if not (args.pca / "complete.json").exists():
        raise ValueError("PCA verification is required before PC diagnostics")
    settings = json.loads((args.metadata / "run.json").read_text())
    samples = pd.read_csv(args.metadata / "samples.tsv", sep="\t")
    groups = pd.read_csv(args.metadata / "groups.tsv", sep="\t").set_index("group").sort_index()
    pca = pd.read_csv(args.pca / "pca_scores_main.tsv", sep="\t").set_index("sample")
    ids = samples["sample"].tolist()
    if pca.index.tolist() != ids:
        raise ValueError("PCA sample order or membership differs")
    dose, ploidy, catalog = query_bcf(args.panel / "genotypes.gt.bcf", ids, "bcftools")
    declared = pd.read_csv(args.pca / "pca_markers.tsv", sep="\t")
    if not set(declared["marker"]) <= set(catalog["locus"]):
        raise ValueError("PCA marker identifiers absent from diagnostic catalog")
    frequencies = make_group_frequencies(
        dose, ploidy, samples.group.to_numpy(), groups.index, settings["min_called_per_group"]
    )
    # Historical complete-family comparison. The locus-wise path above fits
    # different individual sets and does not use this flag for candidate tests.
    complete_individual = np.isfinite(dose).all(axis=0)
    complete_group = np.isfinite(frequencies).all(axis=0)
    keep_i = complete_individual & (np.var(dose, axis=0) > 1e-12)
    keep_g = complete_group & (np.var(frequencies, axis=0) > 1e-12)
    catalog["lfmm_eligible"] = keep_i
    catalog["rda_eligible"] = keep_g
    catalog["called_individuals"] = np.isfinite(dose).sum(axis=0)
    catalog["callable_groups"] = np.isfinite(frequencies).sum(axis=0)
    catalog.to_csv(out / "marker_catalog.tsv.gz", sep="\t", index=False)
    subject = samples.set_index("sample").join(groups, on="group").join(pca)
    group = groups.join(pca.groupby(samples.set_index("sample")["group"]).mean())
    group.to_csv(out / "group_design.tsv", sep="\t", index_label="id")
    subject.to_csv(out / "individual_design.tsv", sep="\t", index_label="id")
    np.save(out / "dosage_complete.npy", dose[:,keep_i])
    np.save(out / "group_frequency_all.npy", frequencies)
    np.save(out / "lfmm_loci.npy", catalog.loc[keep_i,"locus"].to_numpy(dtype=str))
    write_diagnostics(group, subject, settings, (5,10), out)
    details = dict(environments=settings["environments"], geography=["lon","lat"], lfmm_regularization=1e-5,
                   rda_adjusted=True, individuals=len(ids), groups=len(groups), unique_alt=len(catalog),
                   lfmm_markers=int(keep_i.sum()), rda_markers=int(keep_g.sum()))
    partial = out / "complete.json.partial"
    partial.write_text(json.dumps(details, indent=2) + "\n")
    partial.replace(complete)
    print(details, flush=True)


if __name__ == "__main__":
    main()
