"""Common vector exports and Natural Earth backdrop for new panels."""
import json
from functools import lru_cache

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection

from .contract import APPEARANCE, ASSETS

INK = APPEARANCE["ink"]
MUTED = APPEARANCE["muted"]
plt.rcParams.update(APPEARANCE["matplotlib"] | {
    "svg.fonttype": "none", "font.size": 9, "axes.labelcolor": INK,
    "text.color": INK, "xtick.color": INK, "ytick.color": INK,
    "axes.titlesize": 11, "legend.frameon": False,
})


@lru_cache
def rings(asset="world_countries_110m.geojson"):
    data = json.loads((ASSETS / asset).read_text())
    polygons = []
    for feature in data["features"]:
        geom = feature["geometry"]
        if geom is None or geom["type"] not in ("Polygon", "MultiPolygon"):
            continue
        shapes = [geom["coordinates"]] if geom["type"] == "Polygon" else geom["coordinates"]
        polygons.extend(shape[0] for shape in shapes)
    return polygons


def world(ax, bounds=(-180, 180, -55, 80)):
    ax.add_collection(PolyCollection(rings(), facecolors="#edf0ee", edgecolors="#a3afb5",
                                     linewidths=0.3, zorder=0))
    ax.set(xlim=bounds[:2], ylim=bounds[2:], xlabel="Longitude (°)", ylabel="Latitude (°)")
    ax.set_aspect("equal", adjustable="box")


def heading(fig, title, subtitle):
    fig.suptitle(title, fontsize=15, fontweight="bold")
    fig.text(.5, .918, subtitle, color=MUTED, ha="center", va="top", fontsize=8)


def save(fig, folder, stem):
    folder.mkdir(exist_ok=True, parents=True)
    for suffix in ("png", "pdf", "svg"):
        fig.savefig(folder / f"{stem}.{suffix}", dpi=600,
                    metadata={"CreationDate": None, "ModDate": None} if suffix == "pdf"
                    else {"Date": None} if suffix == "svg" else None)
    plt.close(fig)
