"""Triangular local Pearson r² maps in physical chromosome coordinates."""
import numpy as np
import pandas as pd
from matplotlib.ticker import FuncFormatter
from matplotlib.patches import Polygon
from matplotlib.collections import PolyCollection
from matplotlib.colors import Normalize

from common import ASSEMBLY, PILOT_END, write
from linkage import focal_ld
from style import plt, export, heading, FOCAL, MUTED, REF, ENV, ramp


def render(data, locus, env, panel, key, args):
    lo, hi, region = data.window(locus)
    subset = data.breeds.index[data.breeds.population_category.eq("Chinese indigenous")]
    for label, samples in (("all", None), ("chinese_indigenous", subset)):
        ld, n = focal_ld(data, region, locus, samples)
        pairs = pd.DataFrame([(a, b, ld.loc[a, b], n.loc[a, b]) for i, a in enumerate(ld.index)
                              for b in ld.index[i:]], columns=["locus_a", "locus_b", "r2", "n_pair"])
        meta = region.loc[ld.index, ["position", "end", "record_id", "alt_index"]]
        write(pairs, panel / "data" / f"{key}__{label}_pairs.tsv")
        write(meta, panel / "data" / f"{key}__markers.tsv", index=True)

        def draw(scale, mode):
            fig = plt.figure(figsize=(10.6*scale, 5.9*scale))
            cohort = "Frozen cohort" if samples is None else "Chinese indigenous subset"
            heading(fig, "F", "Local linkage disequilibrium", locus, env,
                    "Physical spacing is retained  •  Width reflects spacing between ALT anchors  •  Gray marks undefined r²")
            ax = fig.add_axes([.09, .18, .77, .64])
            cax = fig.add_axes([.88, .31, .017, .39])
            x = meta.position.to_numpy(dtype=float)
            # Keep coincident ALT anchors readable without changing their recorded coordinates.
            for pos in np.unique(x):
                equal = np.flatnonzero(x == pos)
                x[equal] += np.linspace(-.24, .24, len(equal)) if len(equal) > 1 else 0
            edges = np.r_[x[0] - min(500, (x[1]-x[0])/2), (x[1:]+x[:-1])/2,
                          x[-1] + min(500, (x[-1]-x[-2])/2)]
            transform = lambda p, q: ((p+q)/2, (q-p)/2)
            polygons, values = [], []
            for i, a in enumerate(ld.index):
                for j in range(i, len(ld.index)):
                    b = ld.index[j]
                    p, z, q, w = edges[i], edges[i+1], edges[j], edges[j+1]
                    corners = [(p, p), (p, z), (z, z)] if i == j else [(p, q), (p, w), (z, w), (z, q)]
                    polygons.append([transform(u, v) for u, v in corners])
                    values.append(ld.loc[a, b])
            cmap = ramp(ENV[env])
            cmap.set_bad("#b2bac0")
            art = PolyCollection(polygons, array=np.ma.masked_invalid(values), cmap=cmap, norm=Normalize(0, 1),
                                 edgecolors="face", linewidths=.12)
            ax.add_collection(art)
            focus = meta.loc[locus, "position"]
            ax.scatter(focus, -2500, s=42, marker="D", color=FOCAL, clip_on=False)
            ax.axvline(focus, color=FOCAL, ls=":", lw=.8, zorder=0)
            ax.set_xlim(lo, hi)
            ax.set_ylim(-3300, (edges[-1]-edges[0])/2*1.08)
            ax.set_yticks([])
            ax.spines["left"].set_visible(False)
            ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v/1e6:.3f}"))
            ax.set_xlabel(f"Chromosome 1 (Mb, {ASSEMBLY})   |   ±100 kb around POS")
            fig.text(.095, .833, f"{cohort}  •  {int(n.iloc[0, 0]):,} chickens  •  {len(x)} eligible ALT columns",
                     size="small")
            fig.colorbar(art, cax=cax, label="ALT dosage r²")
            if hi > PILOT_END:
                ax.axvspan(PILOT_END, hi, facecolor=REF, hatch="///", alpha=.55, lw=0)
                ax.text((PILOT_END+hi)/2, .60, "Outside pilot", transform=ax.get_xaxis_transform(),
                        ha="center", color=MUTED, size="small")
            return fig

        export(panel, key, f"ld_{label}", args.profile, draw)
