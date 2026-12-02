"""Validate completed Fig. 4 candidate exports and create per-panel checksums."""
import argparse
import json
from pathlib import Path
import re
import subprocess
import xml.etree.ElementTree as ET

import numpy as np
from PIL import Image

from common import HERE, Pilot, digest, read, require

STEMS = {
    "A": ("regional",),
    "B": ("relief", "worldclim"),
    "C": ("raw_gradient", "partial_rank"),
    "D": ("group_alleles", "group_genotypes", "breed_frequency"),
    "E": ("lfmm_robustness", "extended_sensitivity"),
    "F": ("ld_all", "ld_chinese_indigenous"),
    "G": ("architecture", "regulatory_context"),
}
SVG = "{http://www.w3.org/2000/svg}"


def image_size(path, dpi):
    with Image.open(path) as im:
        require(im.format == "PNG" and all(abs(d-dpi) < .2 for d in im.info["dpi"]),
                f"Wrong format or DPI for {path}")
        size = im.size
        im.verify()
    return size


def check_geometry(panel, key, letter, locus, data):
    if letter == "B":
        layout = read(panel / "validation" / f"{key}__pie_layout.tsv")
        source = read(panel / "data" / f"{key}__location_frequency.tsv").set_index("id")
        require(layout.query("view == 'World'").group.nunique() == source.af_target.notna().sum(),
                "World panel omits valid environmental groups")
        require(layout.minimum_edge_gap_pt.min() >= -.15, f"Overlapping map pies in {key}")
        require(np.allclose(source[["af_target", "af_other_alt", "af_ref_count"]].dropna().sum(axis=1), 1),
                "Map allele fractions do not sum to one")
        ratio = layout.radius_pt.pow(2) / layout.group.map(source.called)
        require(ratio.groupby(layout.view).agg(np.ptp).lt(1e-9).all(), "Pie area scaling mismatch")
        return {"worst_pie_edge_gap_pt": float(layout.minimum_edge_gap_pt.min()),
                "maximum_pie_displacement_pt": float(layout.shift_pt.max())}
    if letter == "D":
        groups = read(panel / "data" / f"{key}__groups.tsv").set_index("id")
        calls = read(panel / "data" / f"{key}__group_genotypes.tsv").set_index("id")
        require(groups.called.sum() == 1505 and calls.sum(axis=1).equals(groups.called),
                "D2 GT composition differs from D1 call count")
        return {"groups": len(groups), "called": int(groups.called.sum())}
    if letter == "F":
        counts = {}
        for subset in ("all", "chinese_indigenous"):
            pairs = read(panel / "data" / f"{key}__{subset}_pairs.tsv")
            diag = pairs[pairs.locus_a.eq(pairs.locus_b)]
            require(len(pairs) == len(diag)*(len(diag)+1)//2 and
                    pairs.r2.dropna().between(0, 1).all() and pairs.n_pair.nunique() == 1,
                    f"Invalid LD data for {key} {subset}")
            counts[subset] = {"ALT_columns": len(diag), "n_people": int(pairs.n_pair.iloc[0]),
                              "undefined_cells": int(pairs.r2.isna().sum())}
        return counts
    if letter == "G":
        allele = read(panel / "data" / f"{key}__allele.tsv").iloc[0]
        marker = data.markers.loc[locus]
        require(allele.ref == marker.ref and allele.alt == marker.alt and
                allele.deleted_bp == allele.deleted_end-allele.deleted_start+1,
                "Architecture data do not match the stated deletion")
        details = {"deleted_bp": int(allele.deleted_bp)}
        path = panel / "data" / f"{key}__regulatory_context.tsv"
        if path.is_file():
            features = read(path)
            nearest = np.maximum(0, np.maximum(allele.deleted_start-features.end,
                                                features.start-allele.deleted_end))
            overlap = (features.end.clip(upper=allele.deleted_end) -
                       features.start.clip(lower=allele.deleted_start) + 1).clip(lower=0)
            require(nearest.equals(features.distance_bp) and overlap.equals(features.overlap_bp),
                    "Regulatory feature distance or overlap differs from input coordinates")
            details["regulatory_features_overlapping"] = int(overlap.gt(0).sum())
        return details
    return {}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=HERE)
    parser.add_argument("--bcftools", default="bcftools")
    parser.add_argument("--profile", choices=["paper", "all"], default="paper")
    args = parser.parse_args()
    data = Pilot(args.bcftools)
    pairs = data.candidates
    for source in sorted(HERE.glob("fig4?_*/")):
        panel = args.out / source.name
        letter = panel.name[4]
        validation = {}
        for locus, env in pairs:
            key = f"{locus}__{env.upper()}"
            folder = panel / "output" / "pilot" / key
            stems = STEMS[letter]
            if letter == "E" and not (HERE / "data" / "extended_lfmm.tsv").is_file():
                stems = stems[:1]
            if letter == "G" and not (HERE / "data" / "annotations" / "ensembl_regulation_2026-08.tsv").is_file():
                stems = stems[:1]
            suffixes = (".png", ".pdf", ".svg") + (("_ppt.png",) if args.profile == "all" else ())
            expected = {f"{stem}{suffix}" for stem in stems for suffix in suffixes}
            require({f.name for f in folder.iterdir()} == expected, f"Missing or extra outputs in {folder}")
            files = {}
            for stem in stems:
                png, slide = folder / f"{stem}.png", folder / f"{stem}_ppt.png"
                pdf, svg = folder / f"{stem}.pdf", folder / f"{stem}.svg"
                sizes = {"paper": image_size(png, 600)}
                if args.profile == "all":
                    sizes["ppt"] = image_size(slide, 200)
                info = subprocess.check_output(["pdfinfo", str(pdf)], text=True)
                require(re.search(r"^Pages:\s+1$", info, re.M) and
                        any(locus in "".join(element.itertext()) for element in ET.parse(svg).iter(SVG + "text")),
                        f"PDF or editable SVG check failed for {stem}")
                files[stem] = sizes
            validation[key] = {"rendered": files, "data_checks": check_geometry(panel, key, letter, locus, data)}
        results = panel / "validation" / "outputs.json"
        results.write_text(json.dumps(validation, indent=2) + "\n")
        artifacts = sorted(path for directory in ("output", "data", "validation")
                           for path in (panel / directory).rglob("*")
                           if path.is_file() and path.name != "SHA256SUMS")
        (results.parent / "SHA256SUMS").write_text(
            "".join(f"{digest(path)}  {path.relative_to(panel)}\n" for path in artifacts))
        print(panel.name, sum(len(v["rendered"]) for v in validation.values()), "verified figures", flush=True)


if __name__ == "__main__":
    main()
