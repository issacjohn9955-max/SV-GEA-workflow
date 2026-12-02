"""Prepare coordinate-checked, locus-local reference extracts for A and G."""
import argparse
import re
import gzip

import pandas as pd

from common import ASSEMBLY, CHROM_ACCESSION, HERE, Pilot, digest, require, write
from pathlib import Path
from urllib.parse import unquote

DATA = HERE / "shared" / "annotations"


def trim(ref, alt, position):
    """Represent an explicit allele change after removing identical flanks."""
    if not re.fullmatch("[ACGTN]+", ref) or not re.fullmatch("[ACGTN]+", alt):
        return "unresolved", position, position, 0, 0
    prefix = 0
    for before, after in zip(ref, alt):
        if before != after:
            break
        prefix += 1
    r, a = ref[prefix:], alt[prefix:]
    while r and a and r[-1] == a[-1]:
        r, a = r[:-1], a[:-1]
    kind = "deletion" if r and not a else "insertion" if a and not r else "replacement"
    return kind, position + prefix, position + prefix + max(len(r) - 1, 0), len(r), len(a)


def features(path, chromosome, windows, types=None):
    rows = []
    with path.open() as stream:
        for line in stream:
            if not line.startswith(chromosome + "\t"):
                continue
            _, source, kind, start, end, _, strand, _, attributes = line.rstrip().split("\t")
            if types is not None and kind not in types:
                continue
            start, end = int(start), int(end)
            if not any(start <= hi and end >= lo for lo, hi in windows):
                continue
            attrs = {k: unquote(v) for k, v in (attr.split("=", 1) for attr in attributes.split(";") if "=" in attr)}
            rows.append((chromosome, source, kind, start, end, strand, attrs.get("ID", ""),
                         attrs.get("Parent", ""), attrs.get("gene", attrs.get("Name", "")),
                         attrs.get("transcript_id", ""), attrs.get("classification", ""),
                         attrs.get("method", ""), attrs.get("identity", "")))
    return pd.DataFrame(rows, columns=["source_chrom", "source", "type", "start", "end", "strand",
                                       "id", "parent", "name", "transcript", "classification",
                                       "method", "identity"])


def repeat_features(folder, windows):
    rows = []
    files = [folder / f"{name}.copies.bed.gz" for name in ("LINE", "LTR", "SINE", "DNA")]
    for path in files:
        with gzip.open(path, "rt") as stream:
            for line in stream:
                chrom, start0, end, name, repeat_id, family, _ = line.rstrip().split("\t")
                if chrom != "1":
                    continue
                start, end = int(start0)+1, int(end)
                if any(start <= hi and end >= lo for lo, hi in windows):
                    rows.append((chrom, "RepeatMasker", "repeat", start, end, "", repeat_id, "",
                                 name, "", family, "historical copies BED", ""))
    return pd.DataFrame(rows, columns=["source_chrom", "source", "type", "start", "end", "strand",
                                       "id", "parent", "name", "transcript", "classification",
                                       "method", "identity"]), files


def first_contig(path, expected):
    with path.open("rb") as stream:
        header = stream.readline()
        require(header.startswith(b">" + expected.encode() + b" ") or
                header.strip() == b">" + expected.encode(), f"First contig must be {expected}")
        return read_contig_lines(stream)


def read_contig_lines(stream):
    pieces = []
    for line in stream:
        if line.startswith(b">"):
            break
        pieces.append(line.strip())
    return b"".join(pieces).upper()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--refseq-fasta", type=Path, required=True)
    parser.add_argument("--project-fasta", type=Path, required=True)
    parser.add_argument("--genes", type=Path, required=True)
    parser.add_argument("--repeat-beds", type=Path, required=True)
    args = parser.parse_args()
    pilot = Pilot()
    candidates = sorted({locus for locus, _ in pilot.candidates})
    windows = [pilot.window(locus)[:2] for locus in candidates]
    reference = first_contig(args.refseq_fasta, CHROM_ACCESSION)
    project = first_contig(args.project_fasta, "1")
    require(len(reference) == 196449156 and reference == project,
            "Project and RefSeq Chr1 sequences differ")
    header = args.genes.open().read(4096)
    require("GCF_016699485.2" in header and f"{CHROM_ACCESSION} 1 {len(reference)}" in header,
            "GFF assembly is unverified")
    validations = []
    # Compare every sequence-resolved REF in each regional window with the named assembly.
    regional = pd.concat([pilot.window(locus)[2] for locus in candidates]).drop_duplicates("locus")
    for row in regional.itertuples():
        if re.fullmatch("[ACGTN]+", row.ref):
            end = row.position + len(row.ref) - 1
            match = reference[row.position - 1:end] == row.ref.encode()
            validations.append((row.locus, row.position, end, len(row.ref), match))
    checks = pd.DataFrame(validations, columns=["locus", "position", "last_ref_base", "ref_length", "refseq_match"])
    require(checks.set_index("locus").reindex(candidates).refseq_match.eq(True).all(),
            "Candidate REF allele differs from GRCg7b")
    write(checks, DATA / "reference_checks.tsv")
    genes = features(args.genes, CHROM_ACCESSION, windows, {"gene", "mRNA", "lnc_RNA", "transcript", "exon", "CDS"})
    repeats, beds = repeat_features(args.repeat_beds, windows)
    write(genes, DATA / "refseq106.tsv")
    write(repeats, DATA / "repeatmasker.tsv")
    import hashlib
    sources = [(key, value) for key, value in vars(args).items() if key != "repeat_beds"]
    sources.extend(("repeatmasker_" + path.name.split(".")[0], path) for path in beds)
    records = [(key, value.name, value.stat().st_size, digest(value)) for key, value in sources]
    records.append(("chromosome_sequence", CHROM_ACCESSION, len(reference), hashlib.sha256(reference).hexdigest()))
    write(pd.DataFrame(records, columns=["role", "name", "bytes", "sha256"]), DATA / "sources.tsv")


if __name__ == "__main__":
    main()
