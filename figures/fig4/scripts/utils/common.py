"""Inputs and statistical checks shared by Fig. 4 panels."""
import argparse
import gzip
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys

import numpy as np
import pandas as pd
from scipy import stats

HERE = Path(__file__).resolve().parents[2]
def source_root():
    configured = os.environ.get("FIG4_SOURCE_ROOT")
    options = [Path(configured).expanduser()] if configured else [
        HERE.parents[1],
    ]
    for candidate in options:
        if (candidate / "CURRENT_PILOT.json").is_file():
            return candidate.resolve()
    raise FileNotFoundError("Set FIG4_SOURCE_ROOT to the SV-GEA-workflow checkout containing CURRENT_PILOT.json")


ROOT = source_root()
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "scripts"))

from figures.shared.core import Run, PCS
from figures.shared.contract import BREED_CLASSIFICATION, UNIT
from prepare import decode_gt
from partial_rank import partial_rank

PRIMARY = ("SV000001443_A1", "bio18")
ASSEMBLY = "GRCg7b"
CHROM_ACCESSION = "NC_052532.1"
PILOT_END = 10_000_000
NAMES = {"bio3": "Isothermality", "bio15": "Precipitation seasonality",
         "bio18": "Warmest-quarter precipitation"}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read(path, **kwargs):
    return pd.read_csv(path, sep="\t", **kwargs)


def load_json(path):
    return json.loads(path.read_text())


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def verify_file(path, record):
    require(path.stat().st_size == record["bytes"] and digest(path) == record["sha256"],
            f"Integrity check failed for {path}")


class Pilot:
    def __init__(self, bcftools="bcftools"):
        self.pilot = ROOT / "final_panel_pilot"
        self.frozen = ROOT / "final_panel"
        panel = load_json(ROOT / "CURRENT_PANEL.json")
        pilot = load_json(ROOT / "CURRENT_PILOT.json")
        manifest = load_json(self.pilot / "manifest.json")
        require(panel["status"] == "FROZEN" and pilot["status"] == "COMPLETE" and
                pilot["panel_id"] == panel["panel_id"] and
                pilot["pilot_id"] == manifest["panel_id"] and
                digest(self.frozen / "manifest.json") == panel["manifest_sha256"] ==
                manifest["source_panel_manifest_sha256"] and
                digest(self.pilot / "manifest.json") == pilot["input_manifest_sha256"],
                "Frozen panel or pilot identity mismatch")
        results = self.pilot / "results"
        self.receipts = {"panel_manifest": panel["manifest_sha256"],
                         "pilot_manifest": pilot["input_manifest_sha256"]}
        for filename in ("window.gt.bcf", "window.gt.bcf.csi", "groups.tsv", "samples.tsv", "environment_provenance.tsv"):
            verify_file(self.pilot / filename, manifest["files"][filename])
        for filename in ("groups.tsv", "samples.tsv", "environment_provenance.tsv", "environment_dictionary.tsv"):
            verify_file(self.frozen / filename, load_json(self.frozen / "manifest.json")["files"][filename])
            require(digest(self.frozen / filename) == digest(self.pilot / filename), f"Pilot mismatch in {filename}")
        fingerprint = load_json(results / "run_fingerprint.json")
        verify_file(self.pilot / "run.json", manifest["files"]["run.json"])
        require(fingerprint["config_sha256"] == manifest["files"]["run.json"]["sha256"] and
                all(fingerprint["files"][kind]["sha256"] == manifest["files"][filename]["sha256"]
                    for kind, filename in manifest["model_inputs"].items()),
                "Run fingerprint does not match the locked BCF, design and configuration")
        self.receipts["run_fingerprint"] = digest(results / "run_fingerprint.json")
        for stage in ["prepared", *(f"{method}_pc{pc}" for pc in PCS for method in ("lfmm", "partial", "rda"))]:
            receipt = results / stage / "checkpoint.json"
            checkpoint = load_json(receipt)
            for filename, record in checkpoint["files"].items():
                verify_file(receipt.parent / filename, record)
            self.receipts[stage] = digest(receipt)
            if stage != "prepared":
                require(checkpoint["inputs"]["prepared"] == self.receipts["prepared"],
                        f"{stage} references a different preparation")
        self.run = Run(results, None, 5, None, None)
        self.run.markers["chrom"] = self.run.markers.chrom.astype(str)
        self.markers = self.run.markers.set_index("locus", drop=False)
        self.samples = read(self.frozen / "samples.tsv").set_index("sample")
        self.groups = self.run.group.set_index("id")
        self.frequency = self.run.read("prepared/group_frequency_all.tsv.gz").set_index("id")
        self.bcf = self.pilot / "window.gt.bcf"
        self.bcftools = bcftools
        require(self.run.settings["panel_id"] == pilot["pilot_id"] and
                set(self.samples.index) == set(self.run.person.id) and
                len(self.samples) == pilot["samples"] == 1505 and
                len(self.groups) == pilot["groups"] == 84 and self.groups.block.nunique() == 34 and
                panel["records"] == 79200 and self.frequency.index.equals(self.groups.index),
                "Unexpected samples, groups, blocks or record counts")
        frozen_groups = read(self.frozen / "groups.tsv").set_index("group").loc[self.groups.index]
        cols = [*self.run.env, "lon", "lat"]
        require(np.allclose(self.groups[cols], frozen_groups[cols]) and
                self.groups.block.equals(frozen_groups.block) and
                self.samples.group.equals(self.run.person.set_index("id").loc[self.samples.index, "group"]),
                "Prepared designs differ from the frozen panel")
        self.lfmm = pd.concat([self.run.association("lfmm", pc) for pc in PCS], ignore_index=True)
        self.partial = pd.concat([self.run.association("partial", pc) for pc in PCS], ignore_index=True)
        self.diag = pd.concat([self.run.read(f"lfmm_pc{pc}/diagnostics.tsv") for pc in PCS], ignore_index=True)
        self.rda = pd.concat([self.run.read(f"rda_pc{pc}/global.tsv") for pc in PCS], ignore_index=True)
        self.axes = pd.concat([self.run.read(f"rda_pc{pc}/axes.tsv").assign(pc_count=pc) for pc in PCS], ignore_index=True)
        require((self.rda.global_p > self.run.alpha).all() and not self.axes.eligible.any(),
                "Unexpected pilot RDA gate result")
        counts = self.lfmm[self.lfmm.q.le(self.run.alpha)].groupby(["locus", "environment"]).pc_count.nunique()
        discovery = counts[counts.eq(len(PCS))].index.tolist()
        require(PRIMARY in discovery, "Primary candidate missing from the PC-model intersection")
        self.candidates = [PRIMARY, *(pair for pair in discovery if pair != PRIMARY)]
        self._genotypes = {}
        provenance = read(self.frozen / "environment_provenance.tsv").set_index("sample")
        breeds = read(BREED_CLASSIFICATION).set_index("raw_breed")
        self.breeds = provenance.loc[self.samples.index, ["breed"]].join(breeds, on="breed")
        self.breeds["population_category"] = self.breeds.population_category.fillna("Unclassified")

    def model(self, frame, locus, variable):
        return frame.loc[frame.locus.eq(locus) & frame.environment.eq(variable)].sort_values("pc_count").copy()

    def window(self, locus, radius=100_000):
        marker = self.markers.loc[locus]
        lo, hi = max(1, marker.position - radius), marker.position + radius
        region = self.markers[self.markers.chrom.eq(marker.chrom) &
                              self.markers.position.between(lo, hi)].rename_axis("marker_id").sort_values(["position", "locus"])
        return lo, hi, region

    def gt(self, locus):
        if locus in self._genotypes:
            return self._genotypes[locus]
        marker = self.markers.loc[locus]
        command = [self.bcftools, "query", "-r", f"{marker.chrom}:{marker.position}-{marker.position}",
                   "-f", r"%CHROM\t%POS\t%END\t%ID\t%REF\t%ALT[\t%GT]\n", str(self.bcf)]
        matches = []
        for row in subprocess.check_output(command, text=True).splitlines():
            chrom, pos, end, record, ref, alt, *calls = row.split("\t")
            alts = alt.split(",")
            index = int(marker.alt_index)
            if ((chrom, int(pos), int(end), record, ref) ==
                    (marker.chrom, marker.position, marker.end, marker.record_id, marker.ref)
                    and len(alts) >= index and alts[index - 1] == marker.alt):
                matches.append((alts, calls))
        require(len(matches) == 1, f"BCF identity is ambiguous or missing for {locus}")
        alts, calls = matches[0]
        ids = subprocess.check_output([self.bcftools, "query", "-l", str(self.bcf)], text=True).splitlines()
        require(len(ids) == len(set(ids)) == len(calls) == len(self.samples) and set(ids) == set(self.samples.index),
                "BCF sample IDs differ from frozen sample IDs")
        index = int(marker.alt_index)
        observed = []
        for call in calls:
            ploidy, *dose = decode_gt(call, len(alts))
            if ploidy:
                alleles = tuple(sorted(map(int, call.replace("|", "/").split("/"))))
                observed.append((ploidy, int(dose[index - 1] * ploidy / 2), alleles.count(0),
                                 ploidy - alleles.count(0) - alleles.count(index), "/".join(map(str, alleles))))
            else:
                observed.append((0, 0, 0, 0, "missing"))
        out = pd.DataFrame(observed, index=ids, columns=["ploidy", "target", "ref_count", "other_alt", "gt"])
        out = self.samples.join(out).join(self.breeds[["English_name", "population_category"]])
        require(out.ploidy.gt(0).sum() == marker.called_individuals, "GT call count mismatch")
        self._genotypes[locus] = out
        return out

    def groups_for(self, locus):
        gt = self.gt(locus)
        sums = gt.groupby("group")[["ploidy", "target", "ref_count", "other_alt"]].sum()
        sums["called"] = gt.ploidy.gt(0).groupby(gt.group).sum()
        counts = pd.crosstab(gt.group, gt.population_category)
        sums["category"] = counts.apply(lambda row: row.idxmax() if row.max() == row.sum() else "Mixed", axis=1)
        out = self.groups.join(sums)
        denom = out.ploidy.where(out.called.ge(self.run.settings["min_called_per_group"]))
        for allele in ["target", "ref_count", "other_alt"]:
            out[f"af_{allele}"] = out[allele] / denom
        require(np.allclose(out.af_target, self.frequency[locus], equal_nan=True, atol=1e-9),
                f"GT-based frequencies differ from preparation for {locus}")
        return out

    def residuals(self, locus, variable, pc):
        d = self.groups_for(locus)
        terms = [f"PC{i}" for i in range(1, pc + 1)]
        if self.run.settings["adjust_geography"]:
            terms += ["lon", "lat"]
        x, y, cov = d[self.run.env], d[["af_target"]], d[terms]
        rho, p, n = partial_rank(y, x, cov)
        entry = self.model(self.partial, locus, variable).set_index("pc_count").loc[pc]
        j = self.run.env.index(variable)
        require(np.allclose([rho[0, j], p[0, j], n[0]], [entry.rho, entry.p, entry.n_groups],
                            equal_nan=True, atol=1e-12), "Partial rank replay mismatch")
        d = d.loc[np.isfinite(pd.concat([x, y, cov], axis=1)).all(axis=1)].copy()
        c = d[terms].to_numpy(copy=True)
        c -= c.mean(axis=0)
        c = c / np.sqrt((c*c).mean(axis=0))
        q, _ = np.linalg.qr(np.column_stack([np.ones(len(d)), c]))
        ranks = stats.rankdata(d[[variable, "af_target"]], axis=0)
        ranks -= ranks.mean(axis=0)
        d[["environment_residual", "frequency_residual"]] = ranks - q @ (q.T @ ranks)
        require(np.isclose(d.environment_residual.corr(d.frequency_residual), entry.rho),
                "Plotted residuals differ from original rho")
        return d, entry

    def dosage(self, region):
        path = self.run.root / "prepared/lfmm_dosage.tsv.gz"
        with gzip.open(path, "rt") as stream:
            header = set(stream.readline().rstrip().split("\t"))
        loci = [loc for loc in region.locus if loc in header]
        dose = read(path, usecols=["id", *loci]).set_index("id").loc[self.samples.index, loci]
        require(np.isin(dose.to_numpy(), [0, 1, 2]).all() and dose.nunique().gt(1).all(),
                "Unexpected missing, monomorphic or non-dosage values in LFMM input")
        return dose


def write(frame, path, index=False):
    path.parent.mkdir(parents=True, exist_ok=True)
    frame.to_csv(path, sep="\t", index=index, na_rep="NA", float_format="%.12g")


def entry(panel, render):
    parser = argparse.ArgumentParser(description=f"Render {panel.name} from the frozen 1505-chicken pilot.")
    parser.add_argument("--locus")
    parser.add_argument("--environment", type=str.lower)
    parser.add_argument("--rasters", type=Path, default=os.getenv("SV_WORLDCLIM_RASTERS"))
    parser.add_argument("--out", type=Path, default=HERE, help="Parent of the panel output directories")
    parser.add_argument("--bcftools", default="bcftools")
    parser.add_argument("--profile", choices=["paper", "all", "preview"], default="paper")
    args = parser.parse_args()
    panel = args.out / panel.name
    data = Pilot(args.bcftools)
    pairs = [(locus, env) for locus, env in data.candidates
             if (args.locus is None or args.locus == locus) and
             (args.environment is None or args.environment == env)]
    require(pairs, "No candidate matches the supplied filters")
    for locus, env in pairs:
        key = f"{locus}__{env.upper()}"
        print(f"{panel.name} {key}", flush=True)
        render(data, locus, env, panel, key, args)
    (panel / "validation").mkdir(parents=True, exist_ok=True)
    (panel / "validation" / "inputs.json").write_text(json.dumps(data.receipts, indent=2) + "\n")
