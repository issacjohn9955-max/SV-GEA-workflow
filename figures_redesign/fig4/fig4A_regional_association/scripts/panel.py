"""Genomic tracks in the focal ±100 kb window."""
import numpy as np
from matplotlib.ticker import FuncFormatter
from matplotlib.lines import Line2D

from common import ASSEMBLY, PILOT_END, write
from annotations import trim
from linkage import focal_ld
from style import plt, export, heading, grid, INK, FOCAL, MUTED, REF, ENV
from tracks import genes, repeats

TYPE = {"deletion": "#a5564a", "insertion": "#357d80", "replacement": "#7466a1",
        "unresolved": "#91a0a8"}


def render(data, locus, env, panel, key, args):
    lo, hi, region = data.window(locus)
    focus = region.loc[locus]
    lfmm = data.lfmm.query("pc_count == 5 and environment == @env")
    partial = data.partial.query("pc_count == 5 and environment == @env")
    r2, _ = focal_ld(data, region, locus)
    frame = (region.reset_index(drop=True).merge(lfmm[["locus", "p_gc", "q", "status"]], how="left", on="locus")
             .merge(partial[["locus", "rho", "p", "q", "test_status"]], how="left", on="locus",
                    suffixes=("_lfmm", "_partial")).join(r2[locus].rename("r2"), on="locus"))
    frame["type"] = [trim(r, a, p)[0] for r, a, p in zip(frame.ref, frame.alt, frame.position)]
    output = frame.drop(columns=["ref", "alt"]).assign(ref_length=frame.ref.str.len(), alt_length=frame.alt.str.len())
    write(output, panel / "data" / f"{key}.tsv")
    target = frame.loc[frame.locus.eq(locus)].iloc[0]

    dense = focus.end - focus.position > 10_000

    def draw(scale, mode):
        fig, axes = plt.subplots(6, 1, figsize=(10.6*scale, (10.3 if dense else 8.6)*scale), sharex=True,
                                 gridspec_kw={"height_ratios": [1.7, 1.55, .9, .85, (2.65 if dense else 1.18), .9],
                                              "hspace": .30, "top": .88, "bottom": .10, "left": .17, "right": .95})
        heading(fig, "A", "Regional association and genomic context", locus, env,
                "PC5 shown  •  Filled climate-colored points have q ≤ 0.05  •  Lower ticks mark untested ALT columns")
        for i, (ax, statistic, ylabel) in enumerate(zip(axes[:2], ["p_gc", "p"], ["LFMM2\n−log₁₀(P GC)", "Partial rank\n−log₁₀(P)"])):
            valid = frame[statistic].notna()
            p = -np.log10(frame.loc[valid, statistic].clip(lower=np.finfo(float).tiny))
            sig = frame.loc[valid, ["q_lfmm", "q_partial"][i]].le(data.run.alpha)
            ax.scatter(frame.loc[valid, "position"], p, c=np.where(sig, ENV[env], "#93a6b3"),
                       s=np.where(sig, 26, 11), linewidths=0, zorder=3)
            ax.plot(frame.loc[~valid, "position"], np.full((~valid).sum(), .02), "|", color="#8b9da8",
                    transform=ax.get_xaxis_transform(), markersize=5, linestyle="none")
            if np.isfinite(target[statistic]):
                ax.scatter([focus.position], [-np.log10(target[statistic])],
                           marker="D", s=44, color=FOCAL, edgecolor="white", linewidth=.6, zorder=5)
            ax.text(.015, .90,
                    f"q = {target.q_lfmm:.2g}   •   ALT {focus.alt_index}   •   {focus.position:,} bp" if i == 0
                    else f"ρ = {target.rho:+.3f}   •   q = {target.q_partial:.2g}",
                    transform=ax.transAxes, va="top", color=FOCAL, size="small")
            ax.set_ylim(-.12, max(1, p.max()*1.20))
            ax.set_ylabel(ylabel)
            grid(ax)
        ax = axes[2]
        for row in frame.itertuples():
            color = FOCAL if row.locus == locus else TYPE[row.type]
            ax.hlines(0, row.position, max(row.end, row.position+40), color=color, lw=2.1)
            ax.plot(row.position, 0, "|", color=color, markersize=5)
        ax.set_ylim(-.7, .75)
        ax.set_yticks([])
        ax.set_ylabel("SV spans", rotation=0, ha="right")
        handles = [Line2D([], [], color=TYPE[k], lw=2, label=k.capitalize()) for k in TYPE if k in set(frame.type)]
        ax.legend(handles=handles, loc="upper left", ncols=len(handles), fontsize="x-small", borderaxespad=.15)
        ax = axes[3]
        valid = frame.r2.notna()
        ax.vlines(frame.loc[valid, "position"], 0, frame.loc[valid, "r2"], color=ENV[env], lw=.9)
        ax.scatter(focus.position, 1, marker="D", color=FOCAL, s=29, zorder=5)
        ax.set(ylim=(-.04, 1.13), yticks=[0, .5, 1], ylabel="Focal\ndosage r²")
        genes(axes[4], lo, hi)
        repeats(axes[5], lo, hi)
        for ax in axes:
            ax.axvline(focus.position, color=FOCAL, lw=.85, ls=(0, (3, 3)), alpha=.68, zorder=1)
            if hi > PILOT_END:
                ax.axvspan(PILOT_END, hi, color=REF, alpha=.75, hatch="///", lw=0, zorder=0)
        if hi > PILOT_END:
            axes[0].text((PILOT_END+hi)/2, .7, "Outside pilot", transform=axes[0].get_xaxis_transform(),
                         ha="center", color=MUTED)
        axes[-1].set_xlim(lo, hi)
        axes[-1].xaxis.set_major_formatter(FuncFormatter(lambda x, _: f"{x/1e6:.3f}"))
        axes[-1].set_xlabel(f"Chromosome {focus.chrom} position (Mb, {ASSEMBLY})   |   ±100 kb around POS")
        return fig

    export(panel, key, "regional", args.profile, draw)
