"""Shared coordinate tracks for regional association and allele architecture."""
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import numpy as np

from annotations import DATA
from common import read
from style import FOCAL, INK, MUTED, LINE

TE_COLORS = {"LINE": "#3f7896", "LTR": "#9872a4", "DNA": "#a87544", "SINE": "#4a8a73",
             "Helitron": "#b1864e", "Unknown": "#93a1ac"}


def genomic_axis(ax, lo, hi):
    ax.set_xlim(lo, hi)
    ax.spines[["left", "right", "top"]].set_visible(False)
    ax.tick_params(axis="y", length=0)


def genes(ax, lo, hi):
    table = read(DATA / "refseq106.tsv").fillna("")
    visible = table.start.le(hi) & table.end.ge(lo)
    all_genes = table[table.type.eq("gene") & visible]
    transcripts = table[table.type.isin(["mRNA", "lnc_RNA", "transcript"])]
    exons = table[table.type.eq("exon")]
    cds = table[table.type.eq("CDS")]
    lanes = []
    for g in all_genes.sort_values("start").itertuples():
        isoforms = transcripts[transcripts.parent.eq(g.id)]
        if len(isoforms):
            ranked = isoforms.assign(curated=isoforms.transcript.str.startswith("NM_"),
                                     length=isoforms.end-isoforms.start)
            t = ranked.sort_values(["curated", "length", "transcript"], ascending=[False, False, True]).iloc[0]
            start, end = int(t.start), int(t.end)
        else:
            t, start, end = None, g.start, g.end
        if end < lo or start > hi:
            start, end, t = g.start, g.end, None
        start, end = max(lo, start), min(hi, end)
        center = (start + end) / 2
        span = (hi - lo) * max(.045, len(g.name)*.008)
        label_left = max(lo, center-span/2)
        label_right = min(hi, center+span/2)
        occupied = (min(start, label_left), max(end, label_right))
        lane = next((i for i, stop in enumerate(lanes) if stop + .018*(hi-lo) < occupied[0]), len(lanes))
        if lane == len(lanes):
            lanes.append(occupied[1])
        else:
            lanes[lane] = occupied[1]
        y = -lane
        ax.hlines(y, start, end, color=MUTED, lw=.9)
        if t is not None:
            for features, height in ((exons, .20), (cds, .36)):
                for item in features[features.parent.eq(t.id)].itertuples():
                    ax.add_patch(Rectangle((item.start-.5, y-height/2), item.end-item.start+1,
                                           height, facecolor=INK, lw=0))
        label_x = np.clip(center, lo + span/2, hi - span/2)
        direction = "›" if g.strand == "+" else "‹"
        ax.text(label_x, y+.21, f"{g.name} {direction}", ha="center", va="bottom", size="x-small")
    if not lanes:
        ax.text(.5, .5, "No overlapping RefSeq gene in this window", transform=ax.transAxes,
                ha="center", va="center", color=MUTED)
    ax.set_ylim(-max(0, len(lanes)-1)-.30, .70)
    ax.set_yticks([])
    ax.set_ylabel("RefSeq genes", rotation=0, ha="right", va="center")
    genomic_axis(ax, lo, hi)


def repeats(ax, lo, hi, highlight=None):
    table = read(DATA / "repeatmasker.tsv")
    table = table[table.start.le(hi) & table.end.ge(lo)].copy()
    table["family_class"] = table.classification.fillna("Unknown").str.split("/").str[0]
    ordered = [x for x in TE_COLORS if x in set(table.family_class)]
    ordered += sorted(set(table.family_class) - set(ordered))
    for i, cls in enumerate(ordered):
        for row in table[table.family_class.eq(cls)].itertuples():
            ax.add_patch(Rectangle((row.start-.5, i-.25), row.end-row.start+1, .5,
                                   color=TE_COLORS.get(cls, MUTED), lw=0))
            if highlight is not None and row.end >= highlight[0] and row.start <= highlight[1]:
                ax.text(np.clip((row.start+row.end)/2, lo+.06*(hi-lo), hi-.06*(hi-lo)),
                        i+.32, str(row.name), fontsize="xx-small", ha="center", va="bottom")
    ax.set_ylim(-.6, max(len(ordered)-.20, .65))
    ax.set_yticks(range(len(ordered)), ordered, fontsize="x-small")
    ax.set_ylabel("RepeatMasker", rotation=0, ha="right", va="center")
    genomic_axis(ax, lo, hi)


def interval(ax, start, end, color=FOCAL, alpha=.14):
    ax.axvspan(start-.5, end+.5, color=color, lw=0, alpha=alpha, zorder=0)
