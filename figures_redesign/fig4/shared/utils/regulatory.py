"""Extract Ensembl Regulation 2026-08 annotations in the Fig. 4 windows."""
import argparse
import gzip
from pathlib import Path

import pandas as pd

from annotations import DATA
from common import Pilot, digest, require, write

FILE = "Gallus_gallus.bGalGal1.mat.broiler.GRCg7b.regulatory_features.gff.gz"
URL = ("https://regulation.ensembl.org/api/annotation/v0.15/files/download/2026-08/"
       "gallus_gallus/bGalGal1.mat.broiler.GRCg7b/" + FILE)
BYTES = 4_740_531


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("gff", type=Path)
    args = p.parse_args()
    require(args.gff.stat().st_size == BYTES, "Download byte count differs from Ensembl's release")
    pilot = Pilot()
    windows = [pilot.window(locus)[:2] for locus in {l for l, _ in pilot.candidates}]
    rows = []
    with gzip.open(args.gff, "rt") as handle:
        require(next(handle).strip() == "##gff-version 3", "Expected GFF3")
        for line in handle:
            if not line.startswith("1\t"):
                continue
            chrom, source, kind, lo, hi, _, strand, _, attributes = line.rstrip("\n").split("\t")
            begin, end = int(lo), int(hi)
            require(source == "Ensembl" and 1 <= begin <= end <= 196449156, "Invalid regulatory GFF coordinates")
            if any(begin <= stop and end >= start for start, stop in windows):
                attrs = dict(x.split("=", 1) for x in attributes.split(";") if "=" in x)
                rows.append((chrom, source, kind, begin, end, strand, attrs["ID"],
                             attrs.get("gene_id", ""), attrs.get("gene_biotype", ""),
                             attrs.get("extended_start", ""), attrs.get("extended_end", "")))
    columns = ["chrom", "source", "type", "start", "end", "strand", "id", "gene_id", "gene_biotype",
               "extended_start", "extended_end"]
    write(pd.DataFrame(rows, columns=columns), DATA / "ensembl_regulation_2026-08.tsv")
    receipt = {"file": FILE, "url": URL, "bytes": BYTES, "sha256": digest(args.gff),
               "assembly": "GCF_016699485.2", "chrom": "1", "RefSeq_chrom": "NC_052532.1",
               "coordinates": "1-based inclusive", "release": "2026-08", "rows": len(rows),
               "license_url": "https://www.ensembl.org/about/articles/ensembl-content-disclaimer"}
    write(pd.DataFrame([receipt]), DATA / "ensembl_regulation_source.tsv")


if __name__ == "__main__":
    main()
