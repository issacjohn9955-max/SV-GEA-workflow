#!/usr/bin/env python3
"""Render Fig. 3B–G from the archived final1505 Chr1 pilot."""
import argparse
import hashlib
import itertools
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator
import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control

HERE = Path(__file__).resolve().parents[1]
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT))
from figures.shared import core
from figures.shared.contract import APPEARANCE, CLIMATE, ENV, GEA_CLASSIFICATION, PILOT_RESULTS, POPULATION

INK, GRAY, PALE = "#243648", "#627485", "#bbc3cb"
METHODS = {"LFMM2 only": "#b44c28", "Partial rank only": "#277e78", "Both": "#65439b"}
ALPHA = 0.05
KEY = ["locus", "environment"]
SCOPE = "Pilot · Chr1: 1–10 Mb · 1,505 chickens · 84 environmental groups"
RESULTS = PILOT_RESULTS
OUT, DATA = HERE / "output" / "pilot", HERE / "data" / "pilot"

plt.style.use(ROOT / "figures/shared/sv_gea.mplstyle")
plt.rcParams.update(APPEARANCE["matplotlib"] | {
    "font.size": 9, "axes.titlesize": 10,
    "axes.linewidth": .65, "axes.spines.top": False, "axes.spines.right": False,
    "axes.labelcolor": INK, "text.color": INK, "xtick.color": INK,
    "ytick.color": INK,
    "legend.frameon": False, "figure.constrained_layout.use": False,
})


def require(condition, description):
    if not condition:
        raise ValueError(description)


def heading(fig, title, subtitle):
    fig.text(.5, .971, title, ha="center", va="top", size=15, weight="bold")
    fig.text(.5, .918, f"{SCOPE}\n{subtitle}", ha="center", va="top", size=9, color=GRAY,
             linespacing=1.45)


def save(fig, name):
    for suffix in ("png", "pdf"):
        fig.savefig(OUT / f"Fig3{name}.{suffix}", dpi=600)
    plt.close(fig)


def tabulate(frame, name):
    frame.to_csv(DATA / f"{name}.tsv", sep="\t", index=False, na_rep="NA")


def verified_run():
    """Reuse the native run reader and physical marker coordinate conversion."""
    run = core.Run(RESULTS, None, 3, None, None)
    require(run.settings["kind"] == "observed" and run.env == ENV and run.alpha == ALPHA
            and run.settings["panel_id"] == "chicken_sv_gea_1505_chr1_10mb_20261202",
            "Expected the observed frozen-panel Chr1 pilot")
    for name in ("samples", "groups"):
        frozen = ROOT / "final_panel" / f"{name}.tsv"
        expected = json.loads((RESULTS / "run_fingerprint.json").read_text())["files"][name]["sha256"]
        require(hashlib.sha256(frozen.read_bytes()).hexdigest() == expected,
                f"Frozen {name} differ from the archived pilot inputs")
    frozen_samples = core.table(ROOT / "final_panel" / "samples.tsv").rename(columns={"sample": "id"})
    require(len(run.person) == 1505 and len(run.group) == 84
            and run.person[["id", "group"]].set_index("id").sort_index().equals(
                frozen_samples.set_index("id").sort_index())
            and run.group.set_index("id").n_individuals.sort_index().equals(
                frozen_samples.groupby("group").size().sort_index()),
            "Prepared IDs, membership or group sizes differ from the frozen panel")
    require(run.markers.locus.is_unique and run.coord.chrom.eq("1").all()
            and run.markers.position.between(1, 10_000_000).all(),
            "Expected unique ALT locus IDs with Chr1 pilot coordinates")
    return run


def tested(run, method, pc=3):
    frame = run.association(method, pc)
    if method == "lfmm":
        status, fields, p_col = "status", ["statistic", "p_ols", "p_gc", "q"], "p_gc"
    else:
        status, fields, p_col = "test_status", ["rho", "p", "q"], "p"
    require(not frame.duplicated(KEY).any() and set(frame.environment) == set(ENV)
            and frame.locus.isin(run.markers.locus).all() and frame.pc_count.eq(pc).all(),
            f"Invalid locus–environment keys in {method} PC{pc}")
    use = frame[status].eq("tested")
    require(use.equals(frame.q.notna()) and np.isfinite(frame.loc[use, fields]).all().all(),
            f"Inconsistent testability in {method} PC{pc}")
    result = frame.loc[use].copy()
    for field in fields[1:]:
        require(result[field].between(0, 1).all(), f"Invalid probability in {field}")
    for env, group in result.groupby("environment"):
        expected = false_discovery_control(group[p_col].to_numpy(), method="bh")
        require(np.allclose(group.q, expected, rtol=1e-9, atol=1e-14),
                f"Archived BH q values disagree for {method} PC{pc} {env}")
    result["significant"] = result.q.le(ALPHA)
    return result


def manhattan(run, lfmm):
    coordinates = lfmm.merge(run.coord, on="locus", validate="many_to_one")
    coordinates["score"] = core.plog(coordinates.p_gc)
    fig, axes = plt.subplots(5, 1, sharex=True, sharey=True, figsize=(8.1, 8.6))
    heading(fig, "B   LFMM2 association scans", "PC3 · Calibrated P values · Colored points have BH q ≤ 0.05")
    fig.subplots_adjust(left=.12, right=.97, top=.845, bottom=.083, hspace=.18)
    for ax, env in zip(axes, ENV):
        points = coordinates[coordinates.environment.eq(env)]
        hits = points[points.significant]
        background = points[~points.significant]
        ax.scatter(background.x, background.score, s=5, c=GRAY, alpha=.48,
                   linewidths=0, rasterized=True)
        ax.scatter(hits.x, hits.score, s=24, c=CLIMATE[env], edgecolors=INK, linewidths=.3)
        ax.text(.012, .85, env.upper(), transform=ax.transAxes, color=CLIMATE[env], weight="bold")
        ax.text(.986, .85, f"{len(hits):,} / {len(points):,} significant",
                transform=ax.transAxes, ha="right", color=GRAY, size=8)
        ax.grid(axis="y", linewidth=.45, alpha=.35)
        ax.set_axisbelow(True)
    axes[-1].set(xlim=(0, 10), ylim=(0, coordinates.score.max() * 1.13),
                 xticks=np.arange(0, 11, 2), xlabel="Chromosome 1 position (Mb)")
    axes[-1].yaxis.set_major_locator(MaxNLocator(4, integer=True))
    fig.supylabel("−log₁₀(calibrated P)", x=.038)
    save(fig, "B_manhattan")


def matched_tests(lfmm, partial):
    paired = partial[KEY + ["rho", "q", "significant"]].merge(
        lfmm[KEY + ["statistic", "q", "significant"]], on=KEY, validate="one_to_one",
        suffixes=("_rank", "_lfmm"))
    a, b = paired.significant_lfmm, paired.significant_rank
    paired["support"] = np.select([a & b, a, b], ["Both", "LFMM2 only", "Partial rank only"],
                                  default="Neither")
    return paired


def marginal(paired):
    for env in ENV:
        frame = paired[paired.environment.eq(env)]
        fig = plt.figure(figsize=(7, 6.35))
        heading(fig, f"C   {env.upper()} · Joint association statistics",
                f"PC3 · {len(frame):,} jointly testable ALT loci · BH q ≤ 0.05")
        grid = fig.add_gridspec(2, 2, height_ratios=(1, 4), width_ratios=(4, 1),
                               left=.13, right=.94, bottom=.18, top=.835, hspace=.07, wspace=.07)
        ax = fig.add_subplot(grid[1, 0])
        top = fig.add_subplot(grid[0, 0], sharex=ax)
        right = fig.add_subplot(grid[1, 1], sharey=ax)
        top.hist(frame.rho, bins=24, color=CLIMATE[env], alpha=.78)
        right.hist(frame.statistic, bins=24, orientation="horizontal", color=CLIMATE[env], alpha=.78)
        ax.axhline(0, c=PALE, lw=.7)
        ax.axvline(0, c=PALE, lw=.7)
        handles = []
        for label, color in {"Neither": GRAY, **METHODS}.items():
            points = frame[frame.support.eq(label)]
            background = label == "Neither"
            handle = ax.scatter(points.rho, points.statistic, c=color, s=11 if background else 28,
                                alpha=.45 if background else .95, linewidths=0,
                                rasterized=background, label=f"{label} ({len(points):,})")
            handles.append(handle)
        ax.set(xlabel="Partial rank ρ", ylabel="LFMM2 signed statistic")
        top.set(ylabel="ALT loci")
        right.set(xlabel="ALT loci")
        top.tick_params(axis="x", bottom=False, labelbottom=False)
        right.tick_params(axis="y", left=False, labelleft=False)
        top.yaxis.set_major_locator(MaxNLocator(3, integer=True))
        right.xaxis.set_major_locator(MaxNLocator(3, integer=True))
        fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(.52, .04), ncol=4, fontsize=8)
        save(fig, f"C_{env.upper()}")


def rda_biplot(run):
    prefix = "rda_pc3"
    scores = run.read(f"{prefix}/site_scores.tsv")
    arrows = run.read(f"{prefix}/environment_arrows.tsv").set_index("term")
    axes = run.read(f"{prefix}/axes.tsv")
    fit = run.read(f"{prefix}/global.tsv").iloc[0]
    eligible = axes.eligible.astype(str).str.lower().eq("true")
    require(eligible.equals(axes.q.lt(ALPHA) & (fit.global_p < ALPHA)) and bool(fit.blocked),
            "RDA global/axis gates or spatial restrictions differ from the archived design")
    candidates = run.read(f"{prefix}/exploratory_candidates.tsv")
    if not eligible.any():
        require(candidates.empty, "RDA candidate table must be empty when no axis is eligible")
    coords = scores.merge(run.group[["id", "n_individuals"]], left_on="group", right_on="id",
                          validate="one_to_one")
    require(len(coords) == len(scores) == fit.groups == 84 and set(arrows.index) == set(ENV),
            "RDA group scores or environmental vectors differ from the pilot design")
    classification = GEA_CLASSIFICATION
    if classification.is_file():
        groups = core.table(classification, usecols=["sample", "group", "population_category"])
        ids = run.person[["id", "group"]].rename(columns={"id": "sample"})
        groups = ids.merge(groups, on=["sample", "group"], validate="one_to_one")
        require(len(groups) == len(ids) and groups.population_category.isin(POPULATION).all()
                and groups.groupby("group").population_category.nunique().eq(1).all(),
                "Fig.1 categories must cover each pilot group unambiguously")
        coords = coords.merge(groups[["group", "population_category"]].drop_duplicates(),
                              on="group", validate="one_to_one")
    else:
        coords["population_category"] = "Environmental groups"
    x, y = axes.axis.iloc[:2]
    shares = (100 * axes.set_index("axis").inertia / axes.inertia.sum() * fit.constrained_fraction)
    axes["percent_total_inertia"] = axes.axis.map(shares)
    tabulate(axes, "rda_pc3_axes")
    tabulate(coords.drop(columns="id"), "rda_pc3_groups")
    tabulate(pd.DataFrame([fit]), "rda_pc3_global")
    fig, ax = plt.subplots(figsize=(8.2, 6.45))
    interpretation = "Descriptive ordination" if fit.global_p >= ALPHA else "Partial RDA"
    heading(fig, "D   Partial RDA biplot", f"PC3 · {interpretation} · Blocked permutation P = "
            f"{fit.global_p:.3g} · Adjusted R² = {fit.adjusted_r2:.4f}")
    fig.subplots_adjust(left=.105, right=.68, bottom=.11, top=.84)
    ax.axhline(0, lw=.65, color=PALE)
    ax.axvline(0, lw=.65, color=PALE)
    area = 3.5
    for category, group in coords.groupby("population_category", sort=False):
        ax.scatter(group[x], group[y], s=area * group.n_individuals, alpha=.64,
                   color=POPULATION.get(category, GRAY), edgecolor="white", linewidth=.4)
    vectors = arrows.loc[ENV, [x, y]].to_numpy()
    scale = .67 * (coords[[x, y]].abs().max().to_numpy() / np.abs(vectors).max(axis=0)).min()
    for env, (end_x, end_y) in zip(ENV, vectors * scale):
        color = CLIMATE[env]
        ax.annotate("", xy=(end_x, end_y), xytext=(0, 0),
                    arrowprops={"arrowstyle": "-|>", "lw": 1.35, "color": color, "shrinkA": 0})
        ax.annotate(env.upper(), (end_x, end_y), xytext=(5 if end_x >= 0 else -5, 4),
                    textcoords="offset points", ha="left" if end_x >= 0 else "right",
                    color=color, weight="bold", fontsize=8,
                    bbox={"facecolor": "white", "edgecolor": "none", "alpha": .82, "pad": .8})
    ax.set(xlabel=f"{x} ({shares[x]:.2f}% of total inertia)",
           ylabel=f"{y} ({shares[y]:.2f}% of total inertia)")
    ax.margins(.13)
    size = [ax.scatter([], [], s=area * n, color=GRAY, alpha=.64, label=str(n)) for n in (5, 25, 75)]
    categories = [Line2D([], [], marker="o", linestyle="", color=color, label=category)
                  for category, color in POPULATION.items() if category in set(coords.population_category)]
    if categories:
        legend = ax.legend(handles=categories, loc="upper left", bbox_to_anchor=(1.045, .98),
                           title="Fig. 1 population category", fontsize=8, alignment="left")
        ax.add_artist(legend)
    ax.legend(handles=size, loc="upper left", bbox_to_anchor=(1.045, .62 if categories else .98),
              title="Chickens per group", fontsize=8, labelspacing=1.08, alignment="left")
    save(fig, "D_rda_biplot")
    return fit, eligible, len(candidates)


def pc_sensitivity(run, lfmm):
    discoveries = {}
    for pc in core.PCS:
        archive = run.read(f"lfmm_pc{pc}/discoveries.tsv")
        tests = lfmm if pc == 3 else tested(run, "lfmm", pc)
        hits = tests.loc[tests.significant, KEY]
        require(not archive.duplicated(KEY).any() and archive.q.le(ALPHA).all()
                and archive.pc_count.eq(pc).all()
                and set(archive[KEY].itertuples(index=False, name=None))
                == set(hits.itertuples(index=False, name=None)),
                f"Discovery file differs from the q ≤ 0.05 set for PC{pc}")
        discoveries[pc] = set(hits.itertuples(index=False, name=None))
    union = set.union(*discoveries.values())
    membership = pd.DataFrame(
        [(locus, env, *[(locus, env) in discoveries[pc] for pc in core.PCS])
         for locus, env in sorted(union)], columns=KEY + [f"PC{pc}" for pc in core.PCS])
    tabulate(membership, "lfmm_pc_membership")

    labels = [f"PC{pc}" for pc in core.PCS]
    sizes = membership.groupby(labels).size().to_dict()
    patterns = sorted((flags for flags in itertools.product((False, True), repeat=3) if any(flags)),
                      key=lambda flags: (-sizes.get(flags, 0), -sum(flags), flags))
    counts = [sizes.get(flags, 0) for flags in patterns]
    tabulate(pd.DataFrame([(*flags, count) for flags, count in zip(patterns, counts)],
                          columns=labels + ["locus_environment_pairs"]), "lfmm_pc_intersections")
    raw = run.read("summary/overlap.tsv")
    raw = raw[raw.method.eq("LFMM2") & raw.unit.eq("locus-environment")]
    require(len(raw) == 3, "Expected three archived LFMM2 pairwise PC comparisons")
    matrix = np.full((3, 3), np.nan)
    for index, pc in enumerate(core.PCS):
        if discoveries[pc]:
            matrix[index, index] = 1
    for row in raw.itertuples():
        a, b = discoveries[row.pc_a], discoveries[row.pc_b]
        jaccard = len(a & b) / len(a | b) if a | b else np.nan
        require(row.intersection == len(a & b) and row.union == len(a | b)
                and np.isclose(row.jaccard, jaccard, equal_nan=True),
                "Archived Jaccard comparison differs from discovery sets")
        i, j = core.PCS.index(row.pc_a), core.PCS.index(row.pc_b)
        matrix[i, j] = matrix[j, i] = jaccard
    tabulate(raw, "lfmm_pc_jaccard")

    fig = plt.figure(figsize=(10, 5))
    heading(fig, "E   LFMM2 sensitivity to PC adjustment",
            "BH q ≤ 0.05 · Locus–environment pairs · Repeat detection in the same cohort")
    grid = fig.add_gridspec(2, 2, height_ratios=(2, 1), width_ratios=(1.6, 1),
                           left=.15, right=.94, bottom=.13, top=.82, hspace=.08, wspace=.42)
    bars = fig.add_subplot(grid[0, 0])
    dots = fig.add_subplot(grid[1, 0], sharex=bars)
    heat = fig.add_subplot(grid[:, 1])
    positions = np.arange(len(patterns))
    rectangles = bars.bar(positions, counts, width=.62,
                          color=["#29698a" if sum(flags) > 1 else "#627485" for flags in patterns])
    bars.bar_label(rectangles, fontsize=8, padding=3)
    bars.set(ylabel="Exclusive intersection size", ylim=(0, max(counts + [1]) * 1.24))
    bars.yaxis.set_major_locator(MaxNLocator(4, integer=True))
    bars.tick_params(axis="x", bottom=False, labelbottom=False)
    for col, flags in enumerate(patterns):
        rows = np.flatnonzero(flags)
        dots.scatter([col] * 3, [0, 1, 2], s=22, color="#dce2e8", zorder=2)
        dots.plot([col, col], [rows[0], rows[-1]], color=INK, lw=1.6)
        dots.scatter([col] * len(rows), rows, s=27, color=INK, zorder=3)
    dots.set(xticks=[], yticks=[0, 1, 2], ylim=(2.6, -.6))
    dots.set_yticklabels([f"{label} ({len(discoveries[pc])})" for label, pc in zip(labels, core.PCS)])
    dots.tick_params(axis="y", length=0)
    dots.spines[["left", "bottom"]].set_visible(False)
    dots.set_xlabel("PC sets (total discoveries)")
    palette = plt.get_cmap("Blues").copy()
    palette.set_bad("#eeeeee")
    heat.imshow(matrix, vmin=0, vmax=1, cmap=palette)
    for i, j in np.ndindex(matrix.shape):
        value = matrix[i, j]
        heat.text(j, i, f"{value:.2f}" if np.isfinite(value) else "–", ha="center", va="center",
                  color="white" if value >= .65 else INK)
    heat.set(xticks=[0, 1, 2], yticks=[0, 1, 2], xticklabels=labels, yticklabels=labels,
             title="Pairwise Jaccard similarity")
    heat.spines[:].set_visible(False)
    save(fig, "E_pc_sensitivity")


def qq_plot(run, lfmm):
    diag = run.read("lfmm_pc3/diagnostics.tsv").set_index("environment").loc[ENV]
    counts = lfmm.groupby("environment").significant.agg(["size", "sum"]).loc[ENV]
    require(np.array_equal(counts["size"], diag.tested)
            and np.array_equal(counts["sum"], diag.significant),
            "LFMM2 diagnostics and tested PC3 rows disagree")
    fig = core.qq(run)
    fig.set_size_inches(8.2, 9.3)
    fig._suptitle.remove()
    heading(fig, "F   LFMM2 calibration", "PC3 · Raw and calibrated P values · λ is the raw genomic-control factor")
    fig.subplots_adjust(left=.12, right=.96, top=.827, bottom=.09, wspace=.31, hspace=.57)
    for env, ax in zip(ENV, fig.axes):
        row = diag.loc[env]
        ax.set_title("")
        ax.set_title(f"{env.upper()} · λ = {row.gc_lambda:.2f} · n = {int(row.tested):,}",
                     loc="left", color=INK, fontsize=9)
        ax.set_xlabel("Expected −log₁₀(P)")
        ax.set_ylabel("Observed −log₁₀(P)")
        ax.lines[0].set_color(GRAY)
        ax.lines[1].set_color(CLIMATE[env])
        ax.lines[2].set_color("#a7b0b9")
        ax.lines[2].set_label("Expected")
        limit = ax.lines[2].get_xdata()[-1] * 1.035
        ax.set(xlim=(0, limit), ylim=(0, limit), aspect="equal")
        ax.get_legend().remove()
        ax.legend(handles=ax.lines, labels=["Raw p_ols", "Calibrated p_gc", "Expected"],
                  loc="lower right", fontsize=7, handlelength=1.7)
    tabulate(diag.reset_index(), "lfmm_pc3_calibration")
    save(fig, "F_qq")


def evidence_summary(lfmm, partial, paired, rda):
    fit, eligible, n_candidates = rda
    frame = pd.DataFrame(index=pd.Index(ENV, name="environment"))
    evidence = (("lfmm2", lfmm), ("partial_rank", partial))
    for label, scan in evidence:
        summary = scan.groupby("environment").significant.agg(["size", "sum"])
        frame[f"{label}_tested"] = summary["size"]
        frame[f"{label}_significant"] = summary["sum"]
    grouped = paired.groupby("environment")
    frame["jointly_tested"] = grouped.size()
    for label, column in (("lfmm2", "significant_lfmm"), ("partial_rank", "significant_rank")):
        frame[f"{label}_significant_in_common"] = grouped[column].sum()
    frame["both_significant"] = paired.support.eq("Both").groupby(paired.environment).sum()
    require(frame.notna().all().all() and frame.jointly_tested.le(
        frame[["lfmm2_tested", "partial_rank_tested"]].min(axis=1)).all(),
        "Evidence denominators are inconsistent")
    tabulate(frame.reset_index(), "pc3_evidence_by_environment")
    scopes = {
        "LFMM2 tested": lfmm, "LFMM2 significant": lfmm[lfmm.significant],
        "Partial rank tested": partial, "Partial rank significant": partial[partial.significant],
        "Jointly tested": paired, "Jointly significant": paired[paired.support.eq("Both")],
    }
    tabulate(pd.DataFrame([(name, scan.locus.nunique(), len(scan)) for name, scan in scopes.items()],
                          columns=["set", "unique_alt_loci", "locus_environment_pairs"]),
             "pc3_evidence_totals")

    fig, axes = plt.subplots(1, 3, figsize=(11.2, 5.35), sharey=True,
                             gridspec_kw={"width_ratios": [1.05, .95, 1.2]})
    heading(fig, "G   Association evidence across environments",
            "PC3 · BH q ≤ 0.05 · Counts within each environment are ALT loci")
    fig.subplots_adjust(left=.105, right=.96, top=.77, bottom=.24, wspace=.28)
    colors = [METHODS["LFMM2 only"], METHODS["Partial rank only"], METHODS["Both"]]
    series = [
        ("Tested by each method", ["lfmm2_tested", "partial_rank_tested", "jointly_tested"]),
        ("Significant by each method", ["lfmm2_significant", "partial_rank_significant"]),
        ("Significant among jointly tested",
         ["lfmm2_significant_in_common", "partial_rank_significant_in_common", "both_significant"]),
    ]
    rows = np.arange(len(ENV))
    for ax, (title, columns) in zip(axes, series):
        for offset, (field, color) in zip(np.linspace(-.24, .24, len(columns)), zip(columns, colors)):
            bars = ax.barh(rows + offset, frame[field], height=.20, color=color)
            ax.bar_label(bars, padding=3, fontsize=7, fmt="%d")
        ax.set(title=title, xlim=(0, max(frame[columns].max().max(), 1) * 1.28))
        ax.xaxis.set_major_locator(MaxNLocator(3, integer=True))
        ax.spines["left"].set_visible(False)
        ax.tick_params(axis="y", length=0)
        ax.set_axisbelow(True)
        ax.grid(axis="x", lw=.45, alpha=.4)
    axes[0].set_yticks(rows, [env.upper() for env in ENV])
    axes[0].invert_yaxis()
    for tick, env in zip(axes[0].get_yticklabels(), ENV):
        tick.set_color(CLIMATE[env])
        tick.set_weight("bold")
    for ax, labels in zip(axes, (("LFMM2", "Partial rank", "Jointly tested"),
                                ("LFMM2", "Partial rank"), ("LFMM2", "Partial rank", "Both significant"))):
        handles = [Line2D([], [], color=color, lw=5, label=label)
                   for label, color in zip(labels, colors)]
        ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(-.025, -.1),
                  ncol=2, fontsize=7, columnspacing=1, handlelength=1.1)
    fig.text(.105, .04, f"Partial RDA · {int(fit.loci):,} ALT loci in omnibus model · "
             f"Blocked P = {fit.global_p:.3g} · {eligible.sum()} eligible axes · "
             f"{n_candidates} gated candidates · Across all five environments",
             fontsize=8, color=GRAY)
    save(fig, "G_evidence")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=HERE)
    parser.add_argument("--run", type=Path, default=PILOT_RESULTS)
    args = parser.parse_args()
    global OUT, DATA, RESULTS
    OUT, DATA = args.out / "output/pilot", args.out / "data/pilot"
    RESULTS = args.run
    run = verified_run()
    OUT.mkdir(parents=True, exist_ok=True)
    DATA.mkdir(parents=True, exist_ok=True)
    lfmm = tested(run, "lfmm")
    partial = tested(run, "partial")
    paired = matched_tests(lfmm, partial)
    manhattan(run, lfmm)
    marginal(paired)
    rda = rda_biplot(run)
    pc_sensitivity(run, lfmm)
    qq_plot(run, lfmm)
    evidence_summary(lfmm, partial, paired, rda)
    print(f"Rendered Fig. 3B–G under {OUT}")


if __name__ == "__main__":
    main()
