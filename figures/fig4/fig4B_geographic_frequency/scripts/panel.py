"""Frequency pies on registered WorldClim and Natural Earth raster backgrounds."""
from functools import lru_cache
import json
import numpy as np
import pandas as pd
from PIL import Image
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D
from matplotlib.offsetbox import AnnotationBbox, DrawingArea
from matplotlib.patches import Circle, Patch, Rectangle, Wedge
from matplotlib.colors import Normalize

from common import NAMES, UNIT, digest, require, write
from style import plt, export, heading, FOCAL, INK, MUTED, REF, OTHER, ENV, ramp

from figures.shared.contract import ASSETS
VIEWS = {"World": (-180, 180, -55, 83), "Asia": (54, 151, -8, 57),
         "China and neighboring regions": (73, 136, 16, 54.8)}
EXTENT = (-180, 180, -90, 90)


@lru_cache
def lines(file):
    paths = []
    document = json.loads(file.read_text())
    for f in document.get("features", [document]):
        geom = f["geometry"]
        if not geom:
            continue
        coords, kind = geom["coordinates"], geom["type"]
        if kind == "Polygon":
            paths += coords
        elif kind == "MultiPolygon":
            paths += [ring for poly in coords for ring in poly]
        elif kind == "LineString":
            paths.append(coords)
        elif kind == "MultiLineString":
            paths += coords
    return paths


@lru_cache(maxsize=4)
def load_climate(path):
    with Image.open(path) as source:
        dx, dy, _ = source.tag_v2[33550]
        i, j, _, west, north, _ = source.tag_v2[33922]
        extent = (west-i*dx, west+(source.width-i)*dx, north-(source.height-j)*dy, north+j*dy)
        require(np.allclose(extent, EXTENT), "Unexpected WorldClim extent")
        raw = np.array(source, dtype=np.float32, copy=True)
        bad = float(source.tag_v2[42113])
    raw[(raw <= -9999) | (raw == bad)] = np.nan
    return raw, extent, np.nanpercentile(raw, [2, 98])


def displaced(ax, xy, radius):
    """Resolve pie overlap in typographic points, with a weak pull toward geographic anchors."""
    units = 72 / ax.figure.dpi
    anchors = ax.transData.transform(xy) * units
    bounds = tuple(np.asarray([ax.bbox.x0, ax.bbox.y0, ax.bbox.x1, ax.bbox.y1]) * units)
    places, shift, margins = relax(tuple(map(tuple, anchors)), tuple(radius), bounds)
    coords = ax.transData.inverted().transform(places / units)
    return coords, shift, margins


@lru_cache(maxsize=24)
def relax(anchor_key, radii, bounds):
    anchors, radius = np.array(anchor_key), np.array(radii)
    if not len(radius):
        return np.empty((0, 2)), np.empty(0), np.empty(0)
    places = anchors.copy()
    lower, upper = np.array(bounds).reshape(2, 2)
    for _ in range(200):
        places += (anchors-places)*.022
        for i in range(len(places)):
            for j in range(i):
                delta = places[i]-places[j]
                d = np.linalg.norm(delta)
                gap = radius[i]+radius[j]+.50
                if d < gap:
                    shift = delta/d if d > 1e-9 else np.array([.8, .6])
                    shift *= (gap-d)*.52
                    places[i] += shift
                    places[j] -= shift
        places = np.clip(places, lower+radius[:, None]+1, upper-radius[:, None]-1)
    delta = places[:, None, :] - places
    margins = np.linalg.norm(delta, axis=2) - radius[:, None] - radius
    np.fill_diagonal(margins, np.inf)
    return places, np.linalg.norm(places-anchors, axis=1), margins.min(axis=1)


def pie(ax, xy, radius, values):
    box = DrawingArea(2*radius, 2*radius, 0, 0)
    theta = 90
    for fraction, color in zip(values, [FOCAL, OTHER, REF]):
        if fraction > 0:
            end = theta + fraction * 360
            box.add_artist(Wedge((radius, radius), radius, theta, end,
                                 facecolor=color, linewidth=0))
            theta = end
    box.add_artist(Circle((radius, radius), radius, fill=False, lw=.47, edgecolor=INK))
    ax.add_artist(AnnotationBbox(box, xy, frameon=False, pad=0, zorder=6))


def box(ax, region):
    west, east, south, north = region
    ax.add_patch(Rectangle((west, south), east-west, north-south, fill=False,
                           ls=(0, (3, 2)), ec="#314d5f", lw=.8, zorder=3))


def scale_bar(ax, km, x, y, reference_y):
    deg = km / (111.195 * np.cos(np.deg2rad(reference_y)))
    ax.plot([x, x+deg], [y, y], lw=1.6, solid_capstyle="butt", color=INK, zorder=3)
    ax.text(x+deg/2, y+.7, f"{km:,} km", ha="center", va="bottom", fontsize="xx-small", color=INK)


def render(data, locus, env, panel, key, args):
    groups = data.groups_for(locus)
    write(groups[["lon", "lat", env, "called", "ploidy", "af_target", "af_other_alt", "af_ref_count"]],
          panel / "data" / f"{key}__location_frequency.tsv", index=True)
    if args.rasters is None:
        raise ValueError("Fig. 4B needs --rasters or SV_WORLDCLIM_RASTERS.")
    rasters = args.rasters
    climate_path = rasters / f"wc2.1_5m_bio_{env[3:]}.tif"
    climate, extent, limits = load_climate(climate_path)
    relief_path = ASSETS / "NE1_50M_SR_W.jpg"
    with Image.open(relief_path) as im:
        require(im.width == im.height*2, "Natural Earth raster dimensions differ from 2:1 lon-lat grid")
        relief = np.array(im.convert("RGB"))
    x = np.clip(np.floor((groups.lon+180)*12).astype(int), 0, climate.shape[1]-1)
    y = np.clip(np.floor((90-groups.lat)*12).astype(int), 0, climate.shape[0]-1)
    raster_value = climate[y, x]
    provenance = pd.DataFrame({"group": groups.index, "raster_cell": raster_value,
                               "frozen_value": groups[env], "difference": raster_value-groups[env]})
    write(provenance, panel / "validation" / f"{key}__raster_cells.tsv")
    write(pd.DataFrame([{"raster": climate_path.name, "sha256": digest(climate_path),
                         "vmin": limits[0], "vmax": limits[1], "view_crs": "longitude/latitude WGS84"},
                        {"raster": relief_path.name, "sha256": digest(relief_path)}]),
          panel / "validation" / f"{key}__rasters.tsv")

    for background in ("relief", "worldclim"):
        def draw(scale, mode):
            fig = plt.figure(figsize=(12.3*scale, 7.8*scale))
            climates = background == "worldclim"
            label = f"WorldClim 2.1  •  {NAMES[env]} ({UNIT[env]})" if climates else "Natural Earth shaded relief"
            heading(fig, "B", "Geographic distribution of the target ALT", locus, env,
                    f"{label}  •  Coordinates are representative environmental locations")
            frames = [[.047, .49, .574, .343], [.64, .49, .315, .343], [.10, .124, .604, .319]]
            axes = [fig.add_axes(rect) for rect in frames]
            norm = Normalize(*limits, clip=True)
            cmap = ramp(ENV[env])
            positions = []
            for (title, bounds), ax in zip(VIEWS.items(), axes):
                west, east, south, north = bounds
                ax.set(xlim=(west, east), ylim=(south, north), facecolor="#e5eef1" if climates else "white")
                ax.set_title(title, loc="left", weight="bold", pad=4)
                ax.imshow(climate if climates else relief, extent=extent, origin="upper",
                          aspect="auto", interpolation="nearest" if climates else "bilinear",
                          cmap=cmap if climates else None, norm=norm if climates else None,
                          alpha=.92 if climates else .85, zorder=0)
                if title != "China and neighboring regions":
                    ax.add_collection(LineCollection(lines(ASSETS / "world_countries_110m.geojson"),
                                                     colors="#526f78", alpha=.46, linewidths=.27, zorder=2))
                else:
                    for name, color, width in (("china_provinces", "#465a60", .41),
                                               ("china_maritime", "#526870", .51)):
                        ax.add_collection(LineCollection(lines(ASSETS / f"{name}.geojson"),
                                                         colors=color, linewidths=width, alpha=.70, zorder=2))
                ax.tick_params(bottom=False, left=False, labelbottom=False, labelleft=False)
                for spine in ax.spines.values():
                    spine.set_visible(True)
                    spine.set_edgecolor("#c3cfd2")
                visible = groups[groups.lon.between(west, east) & groups.lat.between(south, north)]
                if title == "World":
                    box(ax, VIEWS["Asia"])
                    radius_multiplier = .49
                elif title == "Asia":
                    box(ax, VIEWS["China and neighboring regions"])
                    scale_bar(ax, 1000, 57, -4.9, -4.9)
                    radius_multiplier = .67
                else:
                    scale_bar(ax, 500, 74.8, 17.1, 17.1)
                    radius_multiplier = .78
                radius_multiplier *= 1.13 if mode == "slide" else 1
                valid = visible[visible.af_target.notna()]
                invalid = visible[visible.af_target.isna()]
                xy = valid[["lon", "lat"]].to_numpy()
                radius = radius_multiplier*np.sqrt(valid.called.to_numpy())
                coords, shift, margins = displaced(ax, xy, radius)
                for (lon, lat), (dx, dy), r, movement, row in zip(xy, coords, radius, shift, valid.itertuples()):
                    if movement > r+.6:
                        ax.plot([lon, dx], [lat, dy], color=INK, lw=.38, alpha=.73, zorder=4)
                        ax.scatter(lon, lat, s=2.8, color=INK, zorder=5)
                    pie(ax, (dx, dy), r, (row.af_target, row.af_other_alt, row.af_ref_count))
                if len(invalid):
                    ax.scatter(invalid.lon, invalid.lat, color=INK, marker="x", s=13, linewidth=.7, zorder=6)
                positions.append(pd.DataFrame({"view": title, "group": valid.index, "longitude": valid.lon,
                                               "latitude": valid.lat, "pie_longitude": coords[:, 0],
                                               "pie_latitude": coords[:, 1], "radius_pt": radius,
                                               "minimum_edge_gap_pt": margins, "shift_pt": shift}))
            if mode == "paper":
                write(pd.concat(positions), panel / "validation" / f"{key}__pie_layout.tsv")
            handles = [Patch(color=FOCAL, label="Target ALT")]
            if groups.other_alt.sum():
                handles.append(Patch(color=OTHER, label="Other ALT"))
            handles.append(Patch(facecolor=REF, edgecolor="#b4bfc4", label="REF"))
            if groups.af_target.isna().any():
                handles.append(Line2D([], [], marker="x", color=INK, ls="", label="Frequency unavailable"))
            fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(.755, .422), borderaxespad=0,
                       title="Allele composition", fontsize="small")
            legend = fig.add_axes([.755, .195, .207, .116])
            legend.axis("off")
            legend.set(xlim=(0, 1), ylim=(0, 1))
            legend.text(0, .98, "Called chickens", va="top", weight="bold", size="small")
            for index, n in enumerate((5, 20, 60)):
                xp = .10 + index*.24
                legend.scatter(xp, .54, s=(2*.78*(1.13 if mode == "slide" else 1))**2*n, edgecolors=INK, facecolors="white", lw=.6)
                legend.text(xp, .13, str(n), ha="center", va="top", size="x-small")
            legend.text(0, -.17, "Size key for the China view", va="top", size="xx-small", color=MUTED)
            if climates:
                colorbar_ax = fig.add_axes([.762, .138, .167, .014])
                c = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap), cax=colorbar_ax,
                                 orientation="horizontal", extend="both")
                c.ax.tick_params(labelsize="xx-small", length=2)
                c.set_label(f"{env.upper()} ({UNIT[env]})", size="x-small", labelpad=2)
            return fig

        export(panel, key, background, args.profile, draw)
