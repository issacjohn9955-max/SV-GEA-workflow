"""Sequence-resolved structural paths and same-assembly annotation."""
from matplotlib.patches import Rectangle
from matplotlib.ticker import FuncFormatter
import pandas as pd
import numpy as np

from annotations import DATA, trim
from common import ASSEMBLY, CHROM_ACCESSION, read, require, write
from style import plt, export, heading, FOCAL, INK, MUTED
from tracks import genes, repeats, interval, genomic_axis


def render(data, locus, env, panel, key, args):
    marker = data.markers.loc[locus]
    data.gt(locus)
    reference_match = read(DATA / "reference_checks.tsv").set_index("locus").loc[locus]
    kind, start, end, deleted, inserted = trim(marker.ref, marker.alt, marker.position)
    require(reference_match.refseq_match and kind == "deletion" and marker.end == end,
            "This structure needs a validated, explicit deletion")
    annotation = []
    for source in ("refseq106", "repeatmasker"):
        rows = read(DATA / f"{source}.tsv")
        rows = rows[rows.start.le(end) & rows.end.ge(start)].copy()
        rows["overlap_bp"] = rows.end.clip(upper=end) - rows.start.clip(lower=start) + 1
        rows["annotation"] = source
        annotation.append(rows)
    overlaps = pd.concat(annotation)
    write(overlaps, panel / "data" / f"{key}__breakpoint_overlaps.tsv")
    record = dict(locus=locus, environment=env, assembly=ASSEMBLY, accession=CHROM_ACCESSION,
                  chrom=marker.chrom, vcf_pos=marker.position, vcf_end=marker.end,
                  record_id=marker.record_id, alt_index=marker.alt_index, kind=kind,
                  deleted_start=start, deleted_end=end, deleted_bp=deleted,
                  inserted_bp=inserted, ref=marker.ref, alt=marker.alt)
    write(pd.DataFrame([record]), panel / "data" / f"{key}__allele.tsv")
    repeats_found = overlaps[overlaps.annotation.eq("repeatmasker")]
    named_genes = overlaps.loc[overlaps.type.eq("gene"), "name"].dropna().unique()
    padding = max(4_000, deleted//4)
    lo, hi = max(1, start-padding), end+padding

    def draw(scale, mode):
        fig, axes = plt.subplots(4, 1, figsize=(10.9*scale, (8.55 if deleted > 10_000 else 6.6)*scale), sharex=True,
                                 gridspec_kw={"height_ratios": [.58, 1.9, (2.5 if deleted > 10_000 else 1.12), 1.24],
                                              "hspace": .28, "top": .87, "bottom": .16, "left": .18, "right": .945})
        heading(fig, "G", "Deletion breakpoints and functional context", locus, env,
                "REF sequence verified against RefSeq  •  RepeatMasker shows reference-repeat overlaps")
        summary, architecture, gene_track, repeat_track = axes
        summary.axis("off")
        summary.text(0, .95, f"{deleted:,} bp deleted   |   chr1:{start:,}–{end:,}   |   ALT {marker.alt_index}",
                     weight="bold", va="top", transform=summary.transAxes)
        gene_text = (f"{len(named_genes)} RefSeq genes overlap" if len(named_genes) > 2
                     else ", ".join(named_genes) if len(named_genes) else "no overlapping RefSeq gene")
        repeat_text = f"{len(repeats_found)} overlapping repeat fragments"
        summary.text(0, .35, f"{marker.record_id}   •   {gene_text}   •   {repeat_text}",
                     size="small", color=MUTED, va="top", transform=summary.transAxes)
        for ax in (architecture, gene_track, repeat_track):
            interval(ax, start, end)
        width = end-start+1
        for y, label in ((1, "REF"), (0, "ALT")):
            architecture.hlines(y, lo, start-.5, color=INK, lw=3)
            architecture.hlines(y, end+.5, hi, color=INK, lw=3)
        architecture.add_patch(Rectangle((start-.5, .89), width, .22, color=FOCAL, lw=0))
        architecture.plot([start-.5, start-.5, end+.5, end+.5], [0, -.21, -.21, 0],
                          color=FOCAL, lw=1, solid_capstyle="round")
        architecture.text((start+end)/2, .45, f"Δ {deleted:,} bp", ha="center", va="center",
                          color=FOCAL, weight="bold")
        architecture.text((start+end)/2, -.30, "ALT joins the two flanks", ha="center",
                          va="top", color=MUTED, size="small")
        architecture.set(ylim=(-.51, 1.4), yticks=[0, 1], yticklabels=["ALT", "REF"])
        architecture.tick_params(labelbottom=False)
        genomic_axis(architecture, lo, hi)
        architecture.spines["bottom"].set_visible(False)
        architecture.tick_params(bottom=False)
        gene_track.tick_params(bottom=False)
        genes(gene_track, lo, hi)
        repeats(repeat_track, lo, hi)
        # Identify the longest overlap for each repeat class in a readable evidence line.
        if len(repeats_found):
            top = repeats_found.sort_values("overlap_bp", ascending=False).head(3)
            details = "   •   ".join(f"{r.name} ({r.overlap_bp:,} bp)" for r in top.itertuples())
            fig.text(.18, .067, "Largest repeat overlaps   " + details, color=MUTED, size="x-small")
        repeat_track.xaxis.set_major_formatter(FuncFormatter(lambda x, _: f"{x/1000:,.2f}"))
        repeat_track.set_xlabel(f"Chromosome 1 position (kb, {ASSEMBLY} / {CHROM_ACCESSION})", labelpad=3)
        return fig

    export(panel, key, "architecture", args.profile, draw)

    from common import PILOT_END
    annotation_path = DATA / "ensembl_regulation_2026-08.tsv"
    if not annotation_path.is_file():
        return
    wide_lo, wide_hi, _ = data.window(locus)
    elements = read(annotation_path)
    elements = elements[elements.start.le(wide_hi) & elements.end.ge(wide_lo)].copy()
    elements["overlap_bp"] = (elements.end.clip(upper=end) - elements.start.clip(lower=start) + 1).clip(lower=0)
    elements["distance_bp"] = np.maximum(0, np.maximum(start-elements.end, elements.start-end))
    write(elements, panel / "data" / f"{key}__regulatory_context.tsv")

    types = {
        "promoter": ("Promoter", "#ad6150"),
        "enhancer": ("Enhancer", "#bb8a34"),
        "EMAR": ("EMAR", "#638f79"),
        "open_chromatin_region": ("Open chromatin", "#557fa4"),
        "CTCF_binding_site": ("CTCF site", "#89709b"),
    }
    overlap = elements[elements.overlap_bp.gt(0)]
    nearest = elements.sort_values(["distance_bp", "type"]).head(1)

    def context(scale, mode):
        fig, (reg, gene, te) = plt.subplots(3, 1, figsize=(10.9*scale, (7.35 if deleted > 10_000 else 6.55)*scale),
                                            sharex=True, gridspec_kw={"left": .22, "right": .955,
                                                                      "top": .78, "bottom": .16, "hspace": .28,
                                                                      "height_ratios": [2.05, 2 if deleted > 10_000 else 1.25, 1]})
        heading(fig, "G2", "Regulatory features in the deletion neighborhood", locus, env,
                "Ensembl Regulation 2026-08  •  EMAR = epigenetically modified accessible region")
        if len(overlap):
            summary = f"{len(overlap)} regulatory annotations intersect the deleted bases"
        elif len(nearest):
            item = nearest.iloc[0]
            summary = f"No overlap with deleted bases   •   Closest feature: {types[item.type][0]}, {item.distance_bp:,} bp"
        else:
            summary = "No Ensembl regulatory features in the displayed window"
        fig.text(.22, .835, summary, color=MUTED, size="small")
        for ax in (reg, gene, te):
            interval(ax, start, end)
            ax.axvline(marker.position, color=FOCAL, lw=.68, linestyle=":", zorder=1)
            if wide_hi > PILOT_END:
                ax.axvspan(PILOT_END, wide_hi, color="#dbe4e9", alpha=.6, lw=0, hatch="///")
        for i, (kind, (_, color)) in enumerate(types.items()):
            for item in elements[elements.type.eq(kind)].itertuples():
                reg.vlines((item.start+item.end)/2, i-.27, i+.27, color=color, lw=.7, alpha=.74)
                reg.add_patch(Rectangle((item.start-.5, i-.27), item.end-item.start+1, .54, color=color, lw=0))
        reg.set(yticks=range(len(types)), yticklabels=[x[0] for x in types.values()],
                ylim=(len(types)-.55,-.55))
        reg.set_ylabel("Ensembl\nRegulation", rotation=0, ha="right", va="center")
        reg.yaxis.set_label_coords(-.13, .5)
        genomic_axis(reg, wide_lo, wide_hi)
        reg.tick_params(bottom=False)
        genes(gene, wide_lo, wide_hi)
        gene.tick_params(bottom=False)
        repeats(te, wide_lo, wide_hi)
        te.xaxis.set_major_formatter(FuncFormatter(lambda x, _: f"{x/1000:,.0f}"))
        te.set_xlabel(f"Chromosome 1 (kb, {ASSEMBLY})   |   ±100 kb around VCF POS")
        return fig

    export(panel, key, "regulatory_context", args.profile, context)
