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
    vector: bool = True
    revision: bool = False

    @property
    def png(self):
        return self.stem.with_suffix(".png")

    @property
    def pdf(self):
        return self.stem.with_suffix(".pdf")

    @property
    def svg(self):
        return self.stem.with_suffix(".svg")


V2_PANELS = {
    1: (
        ("A · Global proxy map", "Fig1A_world"), ("A · China proxy map", "Fig1A_china"),
        ("D · Whole-genome SV PCA", "Fig1D_genome_pca"), ("D · Subgroup Chr1-excluded PCA", "Fig1D_subgroup_loco"),
        ("E · Explained variance", "Fig1E_explained_variance"),
    ),
    2: (
        *((f"A · {e} climate gradient", f"Fig2A_{e}") for e in ("BIO3", "BIO15", "BIO18", "WIND", "SRAD")),
        ("B · Climate by population", "Fig2B_stratified"), ("C · Spearman correlations", "Fig2C_spearman"),
        ("D · Climate and explicit design VIF", "Fig2D_design_vif"),
        ("E · Extreme groups and sample sizes", "Fig2E_extreme_groups"), ("F · Environmental PCA", "Fig2F_environment_pca"),
        ("F · Geographic coverage by category", "Fig2F_group_coverage"),
    ),
    3: (
        *((f"B · {e} LFMM2 pilot scan", f"Fig3B_{e}") for e in ("BIO3", "BIO15", "BIO18", "WIND", "SRAD")),
        ("H · Candidate evidence matrix", "Fig3H_candidate_evidence"),
        ("I · Subgroup and structure sensitivity", "Fig3I_subgroup_sensitivity"),
    ),
    4: (
        ("D/F · Frequency and LD denominators", "Fig4DF_frequency_ld_support"),
        ("E · Candidate influence diagnostics", "Fig4E_influence"),
        ("G · Abdominal-fat ATAC-seq context", "Fig4G_atac_context"),
    ),
    5: (
        ("A · Spatial nested cross-validation", "Fig5A_spatial_design"),
        ("B · Climate prediction skill", "Fig5B_performance"),
        ("C · Observed and OOF predicted climate", "Fig5C_oof"),
        ("D · Incremental value of SV features", "Fig5D_incremental_value"),
        ("E · Spatial residuals", "Fig5E_residual_maps"),
        ("E · Block errors and denominators", "Fig5E_block_errors"),
        ("E · Holdout sensitivity", "Fig5E_holdout_sensitivity"),
        ("F · Foldwise feature eligibility", "Fig5F_eligibility"),
    ),
}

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
        yield Panel(2, label, "frozen_gea", figures / "fig2/output" / stem, vector=False)
    for label, stem in ASSOCIATION_PANELS:
        yield Panel(3, label, "pilot_chr1_10mb_1505", figures / "fig3/output/pilot" / stem, vector=False)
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

    for number, rows in V2_PANELS.items():
        folder = figures / f"fig{number}" / ("output" if number == 5 else "output/v2")
        scope = "frozen_gea" if number in (1, 2) else "pilot_chr1_10mb_1505"
        for label, stem in rows:
            yield Panel(number, label, scope, folder / "paper" / stem, revision=True)


def relative_to_repo(path):
    return path.relative_to(ROOT).as_posix()
