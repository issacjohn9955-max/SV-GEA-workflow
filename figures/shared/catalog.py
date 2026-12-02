"""Enumerate the paper and presentation exports from their canonical locations."""
import csv
from dataclasses import dataclass
from pathlib import Path

from .contract import FIGURES, ROOT


@dataclass(frozen=True)
class Panel:
    number: int
    label: str
    scope: str
    stem: Path
    slide: Path | None = None

    @property
    def png(self):
        return self.stem.with_suffix(".png")

    @property
    def pdf(self):
        return self.stem.with_suffix(".pdf")

    @property
    def svg(self):
        return self.stem.with_suffix(".svg")


CLIMATE_PANELS = (
    ("A · BIO3", "A_bio3"), ("A · BIO15", "A_bio15"), ("A · BIO18", "A_bio18"),
    ("A · WIND", "A_wind"), ("A · SRAD", "A_srad"),
    ("B · Distributions", "B_raincloud"), ("C · Pearson correlations", "C_pearson"),
    ("D · Climate-only VIF", "D_vif"), ("E · Climate extremes", "E_extremes"),
)
ASSOCIATION_PANELS = (
    ("B · LFMM2 Manhattan", "Fig3B_manhattan"),
    *((f"C · {env} matched association statistics", f"Fig3C_{env}")
      for env in ("BIO3", "BIO15", "BIO18", "WIND", "SRAD")),
    ("D · Partial RDA", "Fig3D_rda_biplot"), ("E · PC sensitivity", "Fig3E_pc_sensitivity"),
    ("F · LFMM2 calibration", "Fig3F_qq"), ("G · Evidence by environment", "Fig3G_evidence"),
)
FINE_SCALE_PANELS = (
    ("A", (("A · Regional association", "regional"),)),
    ("B", (("B · Relief map", "relief"), ("B · WorldClim map", "worldclim"))),
    ("C", (("C1 · Observed gradient", "raw_gradient"), ("C2 · Partial rank", "partial_rank"))),
    ("D", (("D1 · Group alleles", "group_alleles"), ("D2 · Group genotypes", "group_genotypes"),
           ("D3 · Breed frequencies", "breed_frequency"))),
    ("E", (("E1 · PC sensitivity", "lfmm_robustness"), ("E2 · K and model sensitivity", "extended_sensitivity"))),
    ("F", (("F · All chickens", "ld_all"), ("F · Chinese indigenous chickens", "ld_chinese_indigenous"))),
    ("G", (("G1 · Breakpoints", "architecture"), ("G2 · Regulatory context", "regulatory_context"))),
)


def panels(figures=FIGURES):
    cohort = figures / "fig1/output/gea"
    for label, stem in (
        ("A · Proxy locations", "Fig1A/Fig1A_map"), ("B · Selected breeds (bar)", "Fig1B_bar/Fig1B_bar"),
        ("B · Selected breeds (lollipop)", "Fig1B_lollipop/Fig1B_lollipop"),
        ("C · Other populations (bar)", "Fig1C_bar/Fig1C_bar"),
        ("C · Other populations (sunburst)", "Fig1C_sunburst/Fig1C_sunburst"),
    ):
        yield Panel(1, label, "frozen_gea", cohort / "paper" / stem, cohort / "ppt" / f"{stem}.png")
    for label, stem in CLIMATE_PANELS:
        yield Panel(2, label, "frozen_gea", figures / "fig2/output" / stem)
    for label, stem in ASSOCIATION_PANELS:
        yield Panel(3, label, "pilot_chr1_10mb_1505", figures / "fig3/output/pilot" / stem)
    with (FIGURES / "fig4/data/candidate_registry.tsv").open() as stream:
        candidates = list(csv.DictReader(stream, delimiter="\t"))
    directories = {path.name[4]: path.name for path in (FIGURES / "fig4").glob("fig4?_*")}
    for candidate in candidates:
        key = f"{candidate['locus']}__{candidate['environment'].upper()}"
        for letter, entries in FINE_SCALE_PANELS:
            folder = figures / "fig4" / directories[letter] / "output/pilot" / key
            for label, stem in entries:
                yield Panel(4, f"{key} · {label}", "pilot_chr1_10mb_1505",
                            folder / stem, folder / f"{stem}_ppt.png")


def relative_to_repo(path):
    return path.relative_to(ROOT).as_posix()
