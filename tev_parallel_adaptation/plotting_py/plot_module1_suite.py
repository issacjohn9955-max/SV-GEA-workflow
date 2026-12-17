import json
import math
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager, gridspec
from matplotlib.collections import LineCollection, PolyCollection
from matplotlib.patches import Circle, Rectangle, Wedge
from matplotlib.lines import Line2D
from PIL import Image
from scipy.stats import pearsonr

import argparse
import os

SCRIPT_DIR = Path(__file__).resolve().parent
MODULE_DIR = SCRIPT_DIR.parent
REPO_DIR = MODULE_DIR.parent

_ap = argparse.ArgumentParser(description="Render all 12 Module 1 publication figures (Python / Matplotlib).")
_ap.add_argument("--data-dir", type=Path, default=Path(os.environ.get("M1_DATA_DIR", MODULE_DIR / "example_data")))
_ap.add_argument("--assets-dir", type=Path, default=Path(os.environ.get("M1_ASSETS_DIR", REPO_DIR / "figures/shared/assets")))
_ap.add_argument("--deliv-dir", type=Path, default=None, help="Dir containing tev29_full_annotated_table.tsv etc. (default: --data-dir)")
_ap.add_argument("--out-dir", type=Path, default=Path(os.environ.get("M1_PY_OUT_DIR", MODULE_DIR / "output_py/Module1_figures")))
_args = _ap.parse_args()

BASE = MODULE_DIR
DATA = _args.data_dir
ASSETS = _args.assets_dir
DELIV = _args.deliv_dir or DATA
OUT_DIR = _args.out_dir
OUT_DIR.mkdir(parents=True, exist_ok=True)

# Configure clean CJK + Latin font
for fp in [
    "/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc",
    "/usr/share/fonts/truetype/arphic/uming.ttc",
]:
    if Path(fp).exists():
        font_manager.fontManager.addfont(fp)
        plt.rcParams["font.family"] = font_manager.FontProperties(fname=fp).get_name()
        break
plt.rcParams.update({
    "axes.unicode_minus": False,
    "font.size": 8.5,
    "axes.titlesize": 10.0,
    "axes.labelsize": 8.5,
    "xtick.labelsize": 7.5,
    "ytick.labelsize": 7.5,
    "legend.frameon": True,
    "legend.facecolor": "white",
    "legend.framealpha": 0.88,
    "legend.edgecolor": "#CBD5E1",
    "pdf.fonttype": 42,
})

# ==============================================================================
# LOAD MAP BASEMAPS (EXACT SV-GEA-workflow BUNDLED NATURAL EARTH + CHINA GIS)
# ==============================================================================
NE_IMG = np.asarray(Image.open(ASSETS / "NE1_50M_SR_W.jpg"))
# Lighten Natural Earth physical relief slightly so pie charts & colored markers pop cleanly
NE_SOFT = np.clip(NE_IMG.astype(float) * 0.42 + 255.0 * 0.58, 0, 255).astype(np.uint8)
def crop_ne(lon0, lon1, lat0, lat1):
    H, W = NE_SOFT.shape[:2]
    x0 = int(round((lon0 + 180.0) / 360.0 * W))
    x1 = int(round((lon1 + 180.0) / 360.0 * W))
    y0 = int(round((90.0 - lat1) / 180.0 * H))
    y1 = int(round((90.0 - lat0) / 180.0 * H))
    return NE_SOFT[y0:y1, x0:x1], (lon0, lon1, lat0, lat1)
NE_WORLD, EXT_WORLD = crop_ne(-112, 146, 3, 60)
NE_CHINA, EXT_CHINA = crop_ne(72, 136, 15, 54)

def load_polygons(geojson_path):
    d = json.loads(Path(geojson_path).read_text())
    polys = []
    for f in d["features"]:
        g = f.get("geometry")
        if not g:
            continue
        if g["type"] == "Polygon":
            polys.append(g["coordinates"][0])
        elif g["type"] == "MultiPolygon":
            for part in g["coordinates"]:
                if part:
                    polys.append(part[0])
    return polys

def load_lines(geojson_path):
    d = json.loads(Path(geojson_path).read_text())
    g = d.get("geometry", d)
    if g["type"] == "MultiLineString":
        return g["coordinates"]
    if g["type"] == "LineString":
        return [g["coordinates"]]
    return []

WORLD_POLYS = load_polygons(ASSETS / "world_countries_110m.geojson")
CHINA_POLYS = load_polygons(ASSETS / "china_provinces.geojson")
CHINA_MARITIME = load_lines(ASSETS / "china_maritime.geojson")

def draw_world_basemap(ax, bounds=(-112, 146, 3, 60)):
    ax.imshow(NE_WORLD, extent=EXT_WORLD, origin="upper", aspect="auto", zorder=0)
    ax.add_collection(PolyCollection(WORLD_POLYS, facecolors="none", edgecolors="#64748B", linewidths=0.35, zorder=1))
    ax.add_collection(LineCollection(CHINA_MARITIME, colors="#475569", linewidths=0.55, linestyles="--", zorder=2))
    ax.set_xlim(bounds[0], bounds[1])
    ax.set_ylim(bounds[2], bounds[3])
    ax.set_aspect("equal", adjustable="box")
    ax.set_facecolor("#DCECF5")
    ax.grid(True, color="#94A3B8", ls=":", lw=0.35, alpha=0.55, zorder=1)
    for sp in ax.spines.values():
        sp.set_edgecolor("#475569")
        sp.set_linewidth(0.6)

def draw_china_basemap(ax, bounds=(72, 136, 15, 54)):
    ax.imshow(NE_CHINA, extent=EXT_CHINA, origin="upper", aspect="auto", zorder=0)
    ax.add_collection(PolyCollection(WORLD_POLYS, facecolors="none", edgecolors="#94A3B8", linewidths=0.3, zorder=1))
    ax.add_collection(PolyCollection(CHINA_POLYS, facecolors="none", edgecolors="#475569", linewidths=0.50, zorder=2))
    ax.add_collection(LineCollection(CHINA_MARITIME, colors="#1E3A5F", linewidths=0.85, linestyles="--", zorder=3))
    ax.set_xlim(bounds[0], bounds[1])
    ax.set_ylim(bounds[2], bounds[3])
    ax.set_aspect("equal", adjustable="box")
    ax.set_facecolor("#DCECF5")
    ax.grid(True, color="#94A3B8", ls=":", lw=0.35, alpha=0.5, zorder=1)
    for sp in ax.spines.values():
        sp.set_edgecolor("#475569")
        sp.set_linewidth(0.6)

def draw_pie_marker(ax, x, y, af, radius, alt_col="#C81E1E", ref_col="#F8FAFC", edge_col="#1E293B", zorder=5):
    if not np.isfinite(af):
        return
    af = float(np.clip(af, 0.0, 1.0))
    if af <= 0.001:
        ax.add_patch(Circle((x, y), radius, facecolor=ref_col, edgecolor=edge_col, linewidth=0.45, zorder=zorder))
    elif af >= 0.999:
        ax.add_patch(Circle((x, y), radius, facecolor=alt_col, edgecolor=edge_col, linewidth=0.45, zorder=zorder))
    else:
        theta = af * 360.0
        ax.add_patch(Wedge((x, y), radius, 90 - theta, 90, facecolor=alt_col, edgecolor="none", zorder=zorder))
        ax.add_patch(Wedge((x, y), radius, 90, 450 - theta, facecolor=ref_col, edgecolor="none", zorder=zorder))
        ax.add_patch(Circle((x, y), radius, facecolor="none", edgecolor=edge_col, linewidth=0.45, zorder=zorder + 0.1))

def great_circle_arc(lon1, lat1, lon2, lat2, n=80):
    """Return great-circle lon/lat points (unwrapped smoothly without dateline jump for NA-EU-Asia)."""
    p1, l1 = math.radians(lat1), math.radians(lon1)
    p2, l2 = math.radians(lat2), math.radians(lon2)
    v1 = np.array([math.cos(p1)*math.cos(l1), math.cos(p1)*math.sin(l1), math.sin(p1)])
    v2 = np.array([math.cos(p2)*math.cos(l2), math.cos(p2)*math.sin(l2), math.sin(p2)])
    dot = np.clip(np.dot(v1, v2), -1.0, 1.0)
    omega = math.acos(dot)
    if omega < 1e-6:
        return np.array([lon1, lon2]), np.array([lat1, lat2])
    ts = np.linspace(0, 1, n)
    pts = np.array([(math.sin((1-t)*omega)*v1 + math.sin(t*omega)*v2)/math.sin(omega) for t in ts])
    lats = np.degrees(np.arcsin(np.clip(pts[:, 2], -1.0, 1.0)))
    lons = np.degrees(np.arctan2(pts[:, 1], pts[:, 0]))
    # If crosses dateline OR shoots above map ceiling (lat > 55.5°N), use smooth bounded Bezier arc
    if np.max(np.abs(np.diff(lons))) > 150 or np.max(lats) > 55.5:
        xm = 0.5 * (lon1 + lon2)
        peak_lat = min(54.0, max(lat1, lat2) + 12.0)
        ym = 2.0 * peak_lat - 0.5 * (lat1 + lat2)
        t = ts
        lons = (1-t)**2 * lon1 + 2*(1-t)*t * xm + t**2 * lon2
        lats = (1-t)**2 * lat1 + 2*(1-t)*t * ym + t**2 * lat2
    return lons, lats

def draw_parallel_arc(ax, lon1, lat1, lon2, lat2, label="", color="#1D4ED8", lw=1.6, label_dy=1.6, zorder=8):
    xs, ys = great_circle_arc(lon1, lat1, lon2, lat2)
    ax.plot(xs, ys, color="white", lw=lw + 1.4, alpha=0.85, zorder=zorder - 0.1)
    ax.plot(xs, ys, color=color, lw=lw, ls="--", alpha=0.95, zorder=zorder)
    if label:
        mid = len(xs) // 2
        y_pos = min(float(ys[mid]) + label_dy, 52.8)
        va = "top" if y_pos >= 52.5 else "bottom"
        ax.text(xs[mid], y_pos, label, ha="center", va=va,
                fontsize=7.0, fontweight="bold", color=color,
                bbox=dict(boxstyle="round,pad=0.2", fc="white", ec=color, lw=0.7, alpha=0.93),
                zorder=zorder + 1)

def save_fig(fig, stem):
    fig.savefig(OUT_DIR / f"{stem}.png", dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(OUT_DIR / f"{stem}.pdf", bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"Saved {stem}.png & .pdf")

# ==============================================================================
# LOAD MODULE 1 DATA
# ==============================================================================
groups = pd.read_csv(DATA / "groups_84_module1.tsv", sep="\t")
ind = pd.read_csv(DATA / "individuals_1505_module1.tsv", sep="\t")
rda_m = pd.read_csv(DATA / "rda_66082_manhattan.tsv.gz", sep="\t", dtype={"chrom": str})
rda_arr = pd.read_csv(DATA / "rda_arrows.tsv", sep="\t")
rda_ax = pd.read_csv(DATA / "rda_axes.tsv", sep="\t")
rda_sc = pd.read_csv(DATA / "rda_site_scores_1505.tsv", sep="\t")
reg_ld = pd.read_csv(DATA / "module1_regional_ld_and_assoc.tsv", sep="\t", dtype={"chrom": str})
env35 = pd.read_csv(DATA / "module1_35env_lfmm_gls.tsv", sep="\t")
gtf = pd.read_csv(DATA / "module1_gtf_genes.tsv", sep="\t", dtype={"chrom": str})
m29 = pd.read_csv(DELIV / "tev29_full_annotated_table.tsv", sep="\t", dtype={"chrom": str})
par = pd.read_csv(DELIV / "tev29_parallel_region_enrichment.tsv", sep="\t")
rcp = pd.read_csv(DELIV / "region_climate_profiles.tsv", sep="\t").set_index("region")

M1_SPECS = [
    {
        "locus": "SV000026536_A1", "gene": "SOX5", "te": "LTR/ERV2 (RSV_INT) 7,531 bp INS",
        "env": "bio18", "env_cn": "最热季降水 bio18 (mm)", "sign": -1, "chrom": "1", "pos": 65991669,
        "alt_col": "#C81E1E",
        "arcs": [((10.3, 43.5), (86.9, 29.1), "7,259 km | PC=0.53\nEU 59.5% ↔ 西藏 13.4% (峰60%)")],
        "cn_peaks": ["E013", "E017", "E009", "E082"],
    },
    {
        "locus": "SV000019070_A1", "gene": "ELOVL4", "te": "LTR/ERV3 (GGERVL-A) 3,047 bp INS",
        "env": "bio18", "env_cn": "最热季降水 bio18 (mm)", "sign": -1, "chrom": "3", "pos": 78952945,
        "alt_col": "#B91C1C",
        "arcs": [((5.5, 48.0), (102.0, 30.1), "7,627 km | PC=0.37\nEU 13.8% ↔ 青藏 11.1% / 华北 7.5%")],
        "cn_peaks": ["E054", "E039", "E013"],
    },
    {
        "locus": "SV000018242_A1", "gene": "HS3ST5 (邻 22.6kb)", "te": "DNA/TcMar (Mariner1b) 122 bp DEL",
        "env": "bio18", "env_cn": "最热季降水 bio18 (mm)", "sign": -1, "chrom": "3", "pos": 64349049,
        "alt_col": "#D97706",
        "arcs": [((10.3, 43.5), (79.9, 37.1), "6,996 km | PC=0.48\nEU 30.2% ↔ 西北 21.7% ↔ 青藏 14.2%")],
        "cn_peaks": ["E017", "E016", "E009"],
    },
    {
        "locus": "SV000033590_A1", "gene": "chr1:164.9Mb (基因间)", "te": "LTR/ERV3 (GGLTR3E1) 100 bp INS",
        "env": "bio18", "env_cn": "最热季降水 bio18 (mm)", "sign": -1, "chrom": "1", "pos": 164860658,
        "alt_col": "#EA580C",
        "arcs": [((-76.0, 39.5), (8.0, 47.0), "6,400+ km (北美65%↔欧50%)"),
                 ((8.0, 47.0), (88.0, 38.0), "6,600 km (欧50%↔西北58%)")],
        "cn_peaks": ["E012", "E009", "E016"],
    },
    {
        "locus": "SV000050372_A1", "gene": "PSMC3", "te": "LINE/CR1 (CR1_GG) 53 bp DEL",
        "env": "srad_wettest", "env_cn": "最湿季太阳辐射 srad_wettest (W/m²)", "sign": -1, "chrom": "5", "pos": 22406751,
        "alt_col": "#7C3AED",
        "arcs": [((-74.0, 40.5), (10.3, 43.5), "6,620 km | PC=0.74\n北美 51.9% ↔ 欧洲 56.0%"),
                 ((10.3, 43.5), (102.1, 28.2), "8,200 km\n欧洲 56% ↔ 云贵 29.5%")],
        "cn_peaks": ["E041", "E029", "E050"],
    },
    {
        "locus": "SV000060661_A1", "gene": "PDE1C", "te": "LINE/CR1 (CR1-X1) 88 bp DEL",
        "env": "wind_coldest", "env_cn": "最冷季风速 wind_coldest (m/s)", "sign": +1, "chrom": "2", "pos": 48143787,
        "alt_col": "#0F766E",
        "arcs": [((-74.0, 40.5), (86.9, 29.1), "11,998 km | PC=0.58\n北美 46.9% ↔ 华北 21.9% / 青藏 14.7%")],
        "cn_peaks": ["E015", "E062", "E013"],
    },
    {
        "locus": "SV000034200_A1", "gene": "STARD13", "te": "LINE/CR1 (CR1_GG) 1,359 bp INS",
        "env": "srad_wettest", "env_cn": "最湿季太阳辐射 srad_wettest (W/m²)", "sign": -1, "chrom": "1", "pos": 173902234,
        "alt_col": "#2563EB",
        "arcs": [((-74.0, 40.5), (99.7, 29.1), "12,233 km | PC=0.55\n北美 41.4% ↔ 青藏 9.6% / 云贵 8.4%")],
        "cn_peaks": ["E050", "E029", "E031"],
    },
]

MAJOR_9 = [
    "北美温带(NA)", "欧洲温带/地中海(EU)", "西北干旱/黄土高原(NW)",
    "青藏高原(>2800m)", "华北/东北温带(NC)", "云贵/横断高原(YG)",
    "华中/华东/西南盆地(EC)", "华南/岭南湿热区(SC)", "东南亚/滇南热带(SEA)",
]
REG_SHORT = {
    "北美温带(NA)": "北美", "欧洲温带/地中海(EU)": "欧洲", "西北干旱/黄土高原(NW)": "西北高原",
    "青藏高原(>2800m)": "青藏高原", "华北/东北温带(NC)": "华北东北", "云贵/横断高原(YG)": "云贵高原",
    "华中/华东/西南盆地(EC)": "华中华东", "华南/岭南湿热区(SC)": "华南湿热", "东南亚/滇南热带(SEA)": "东南亚",
    "南亚热带(SA)": "南亚", "东北亚/日韩(NEA)": "日韩",
}
REG_COLORS = {
    "北美温带(NA)": "#1D4ED8", "欧洲温带/地中海(EU)": "#EA580C", "西北干旱/黄土高原(NW)": "#92400E",
    "青藏高原(>2800m)": "#7C3AED", "华北/东北温带(NC)": "#475569", "云贵/横断高原(YG)": "#0891B2",
    "华中/华东/西南盆地(EC)": "#65A30D", "华南/岭南湿热区(SC)": "#DC2626", "东南亚/滇南热带(SEA)": "#15803D",
    "南亚热带(SA)": "#EC4899", "东北亚/日韩(NEA)": "#CA8A04",
}

# ==============================================================================
# FIGURE 1: CLIMATE DRIVERS WORLD + CHINA MAPS (bio18, srad_wettest, wind_coldest)
# ==============================================================================
def plot_fig1_climate_maps():
    fig = plt.figure(figsize=(14.5, 11.2))
    gs = gridspec.GridSpec(3, 2, width_ratios=[1.55, 1.0], wspace=0.14, hspace=0.22)
    drivers = [
        ("bio18", "A. 最热季降水 bio18 (mm) — 欧洲 / 西北 / 青藏共享低夏雨冷凉特征", "YlGnBu",
         [((10.3, 43.5), (86.9, 29.1), "低夏雨趋同带 (7,259 km)", "#B91C1C")]),
        ("srad_wettest", "B. 最湿季太阳辐射 srad_wettest (W/m²) — 欧美与云贵/青藏共享雨季低辐射", "Spectral_r",
         [((-74.0, 40.5), (10.3, 43.5), "跨大西洋低辐射 (6,620 km)", "#6D28D9"),
          ((10.3, 43.5), (101.0, 28.5), "欧亚低辐射桥", "#6D28D9")]),
        ("wind_coldest", "C. 最冷季风速 wind_coldest (m/s) — 北美 / 欧洲 / 青藏共享冬季强冷风", "PuBuGn",
         [((-74.0, 40.5), (86.9, 29.1), "跨太平洋强冷风 (11,998 km)", "#0F766E")]),
    ]
    for row_i, (col, title, cmap, arcs) in enumerate(drivers):
        vmin, vmax = float(groups[col].quantile(0.02)), float(groups[col].quantile(0.98))
        # Left: Global map
        ax_w = fig.add_subplot(gs[row_i, 0])
        draw_world_basemap(ax_w, (-110, 146, 3, 60))
        sc = ax_w.scatter(groups["lon"], groups["lat"], s=22 + 2.6 * groups["n_samples"],
                          c=groups[col], cmap=cmap, vmin=vmin, vmax=vmax,
                          edgecolors="#1E293B", linewidths=0.5, alpha=0.92, zorder=6)
        for p1, p2, lbl, acol in arcs:
            draw_parallel_arc(ax_w, p1[0], p1[1], p2[0], p2[1], label=lbl, color=acol, lw=1.4, label_dy=1.8)
        ax_w.set_title(title, loc="left", fontsize=9.8, fontweight="bold", pad=4)
        ax_w.set_ylabel("纬度 (°N)", fontsize=8)
        if row_i == 2:
            ax_w.set_xlabel("经度 (°E)", fontsize=8)
        # Right: China zoom map
        ax_c = fig.add_subplot(gs[row_i, 1])
        draw_china_basemap(ax_c, (72, 136, 15, 54))
        sub = groups[groups["lon"].between(72, 136) & groups["lat"].between(15, 54)]
        ax_c.scatter(sub["lon"], sub["lat"], s=26 + 2.8 * sub["n_samples"],
                     c=sub[col], cmap=cmap, vmin=vmin, vmax=vmax,
                     edgecolors="#1E293B", linewidths=0.5, alpha=0.92, zorder=6)
        ax_c.set_title(f"中国及周边放大（{col}）", loc="left", fontsize=9.3, fontweight="bold", pad=4)
        if row_i == 2:
            ax_c.set_xlabel("经度 (°E)", fontsize=8)
        cb = fig.colorbar(sc, ax=[ax_w, ax_c], fraction=0.018, pad=0.015, shrink=0.88)
        cb.set_label(col, fontsize=8)
    fig.suptitle("模式 1 三大主导气候因子的全球与中国精细地理分布（84 个环境组，点面积 ∝ 样本量）", fontsize=12.5, fontweight="bold", y=0.985)
    save_fig(fig, "FigM1_01_climate_drivers_world_china_maps")

# ==============================================================================
# FIGURE 2: ALL 7 LOCI GLOBAL PIE-CHART MAPS OVERVIEW (4 x 2)
# ==============================================================================
def plot_fig2_7loci_world_overview():
    fig, axes = plt.subplots(4, 2, figsize=(15.5, 13.8))
    plt.subplots_adjust(wspace=0.08, hspace=0.22)
    for idx, sp in enumerate(M1_SPECS):
        ax = axes.flat[idx]
        draw_world_basemap(ax, (-110, 146, 3, 60))
        loc = sp["locus"]
        af_col = f"{loc}_af"
        n_col = f"{loc}_n"
        # Sort so high-AF pies render on top!
        g_ord = groups.sort_values(af_col, ascending=True)
        for r in g_ord.itertuples():
            af = getattr(r, af_col)
            n = getattr(r, n_col)
            rad = 1.15 + 0.25 * math.sqrt(max(n, 4))
            draw_pie_marker(ax, r.lon, r.lat, af, rad, alt_col=sp["alt_col"], ref_col="#F8FAFC", zorder=4 + (af if np.isfinite(af) else 0)*3)
        for p1, p2, lbl in sp["arcs"]:
            short_lbl = lbl.split("\n")[0]
            draw_parallel_arc(ax, p1[0], p1[1], p2[0], p2[1], label=short_lbl, color="#1E3A8A", lw=1.35, label_dy=1.6)
        r_val = m29.loc[m29["locus"] == loc, "signed_r_best_env"].iloc[0]
        z_val = m29.loc[m29["locus"] == loc, "z"].iloc[0]
        ax.set_title(f"({chr(65+idx)}) {loc} | {sp['gene']} — {sp['env']} (r={r_val:+.2f}, z={z_val:.2f})", loc="left", fontsize=9.2, fontweight="bold", pad=4)
        if idx >= 6:
            ax.set_xlabel("经度 (°E)", fontsize=8)
        if idx % 2 == 0:
            ax.set_ylabel("纬度 (°N)", fontsize=8)

    # Panel H: Legend + Trans-Continental Summary Card (perfect circular pies!)
    ax_h = axes.flat[7]
    ax_h.axis("off")
    ax_h.set_xlim(0, 16); ax_h.set_ylim(0, 6.2)
    ax_h.set_aspect("equal", adjustable="box")
    ax_h.add_patch(Rectangle((0.15, 0.12), 15.7, 5.96, facecolor="#F8FAFC", edgecolor="#CBD5E1", linewidth=1.2))
    ax_h.text(0.6, 5.55, "(H) 图例说明与模式 1 跨洲趋同核心指标", fontsize=10.2, fontweight="bold", color="#1B365D")
    for xi, afv, lab in [(1.6, 0.0, "AF = 0%"), (4.0, 0.25, "25%"), (6.4, 0.50, "50%"), (8.8, 0.75, "75%"), (11.2, 1.0, "100%")]:
        draw_pie_marker(ax_h, xi, 4.72, afv, 0.42, alt_col="#C81E1E", ref_col="#F8FAFC")
        ax_h.text(xi, 4.18, lab, ha="center", va="top", fontsize=7.6, fontweight="bold", color="#1E293B")
    ax_h.text(0.6, 3.45, "• 饼图着色：彩色扇区 = ALT 适应等位基因频率；浅白扇区 = REF 频率", fontsize=7.9, color="#1E293B")
    ax_h.text(0.6, 2.98, "• 饼图半径：按群体样本量 √n 缩放（84 环境组 / 1,505 只） · 蓝虚线 = 大圆距离与 PC 距离", fontsize=7.9, color="#1E3A8A")
    ax_h.text(0.6, 2.38, "模式 1 跨洲平行核心汇总（扣除 n=4 南亚单点噪声）：", fontsize=8.2, fontweight="bold", color="#1B365D")
    bullets = [
        "1. SOX5 / ELOVL4 / HS3ST5 (bio18-)：欧洲 ↔ 青藏/西北 6,996–7,627 km 同步高频",
        "2. chr1:164.9Mb (bio18-)：北美 65% ↔ 西北 58% ↔ 欧洲 50% 跨三洲平行",
        "3. PSMC3 / STARD13 (srad_w-)：欧洲/北美 ↔ 云贵/青藏 6,620–12,233 km 平行",
        "4. PDE1C (wind_c+)：北美 47% ↔ 华北 22% / 青藏 15% 跨太平洋 11,998 km 平行",
    ]
    for bi, bt in enumerate(bullets):
        ax_h.text(0.8, 1.88 - bi * 0.43, bt, fontsize=7.6, color="#334155")

    fig.suptitle("模式 1：7 个跨洲平行气候适应 TEV 全球等位基因频率饼图与大圆趋同连线全景图", fontsize=13, fontweight="bold", y=0.955)
    save_fig(fig, "FigM1_02_7loci_global_pie_maps_overview")

# ==============================================================================
# FIGURE 3: ALL 7 LOCI CHINA & PLATEAU DETAIL MAPS (4 x 2, WITH PROVINCES + MARITIME)
# ==============================================================================
def plot_fig3_7loci_china_detail():
    fig, axes = plt.subplots(4, 2, figsize=(14.5, 15.2))
    plt.subplots_adjust(wspace=0.08, hspace=0.20)
    sub_cn = groups[groups["lon"].between(72, 136) & groups["lat"].between(15, 54)].copy()

    for idx, sp in enumerate(M1_SPECS):
        ax = axes.flat[idx]
        draw_china_basemap(ax, (72, 136, 15, 54))
        loc = sp["locus"]
        af_col = f"{loc}_af"
        n_col = f"{loc}_n"
        g_ord = sub_cn.sort_values(af_col, ascending=True)
        for r in g_ord.itertuples():
            af = getattr(r, af_col)
            n = getattr(r, n_col)
            rad = 0.62 + 0.14 * math.sqrt(max(n, 4))
            draw_pie_marker(ax, r.lon, r.lat, af, rad, alt_col=sp["alt_col"], ref_col="#F8FAFC", zorder=4 + (af if np.isfinite(af) else 0)*3)
        # Annotate top Chinese peak groups cleanly with non-overlapping offsets
        pk_df = sub_cn[sub_cn["group"].isin(sp["cn_peaks"])].sort_values("lat", ascending=False)
        off_cycle = [(-32, 10), (14, 12), (-30, -14), (16, -14)]
        for pi, pr in enumerate(pk_df.itertuples()):
            af = getattr(pr, af_col)
            dx, dy = off_cycle[pi % len(off_cycle)]
            ax.annotate(f"{pr.group}:{af*100:.0f}%", (pr.lon, pr.lat),
                        xytext=(dx, dy), textcoords="offset points",
                        ha="right" if dx < 0 else "left", fontsize=6.9, fontweight="bold", color="#111827",
                        bbox=dict(boxstyle="round,pad=0.14", fc="white", ec=sp["alt_col"], lw=0.6, alpha=0.90),
                        arrowprops=dict(arrowstyle="-", color=sp["alt_col"], lw=0.65), zorder=12)
        ax.set_title(f"({chr(65+idx)}) {loc} | {sp['gene']}（{sp['env']}）", loc="left", fontsize=9.4, fontweight="bold", pad=4)
        if idx >= 6:
            ax.set_xlabel("经度 (°E)", fontsize=8)
        if idx % 2 == 0:
            ax.set_ylabel("纬度 (°N)", fontsize=8)

    # Panel H: China Regional Comparison Summary
    ax_h = axes.flat[7]
    cn_regs = ["西北干旱/黄土高原(NW)", "青藏高原(>2800m)", "华北/东北温带(NC)", "云贵/横断高原(YG)", "华中/华东/西南盆地(EC)", "华南/岭南湿热区(SC)"]
    mat = np.zeros((len(M1_SPECS), len(cn_regs)))
    for i, sp in enumerate(M1_SPECS):
        loc = sp["locus"]
        for j, rg in enumerate(cn_regs):
            sg = groups[groups["region"] == rg]
            tot_n = sg[f"{loc}_n"].sum()
            tot_alt = (sg[f"{loc}_af"].fillna(0) * 2 * sg[f"{loc}_n"]).sum()
            mat[i, j] = (tot_alt / (2 * tot_n) * 100) if tot_n > 0 else 0
    im = ax_h.imshow(mat / np.maximum(mat.max(axis=1, keepdims=True), 1.0), cmap="YlOrRd", aspect="auto", vmin=0, vmax=1)
    ax_h.set_yticks(range(len(M1_SPECS)), [f"{s['gene']}\n({s['env']})" for s in M1_SPECS], fontsize=7.6)
    ax_h.set_xticks(range(len(cn_regs)), [REG_SHORT[r] for r in cn_regs], fontsize=7.8, rotation=20, ha="right")
    for i in range(len(M1_SPECS)):
        for j in range(len(cn_regs)):
            v = mat[i, j]
            ax_h.text(j, i, f"{v:.1f}%", ha="center", va="center", fontsize=7.2,
                      color="white" if (v / max(mat[i].max(), 1.0)) > 0.62 else "#111827", fontweight="bold")
    ax_h.set_title("(H) 中国 6 大生态区频率对比（行内标准化着色，数字为实际 AF%）", loc="left", fontsize=9.0, fontweight="bold", pad=4)

    fig.suptitle("模式 1：7 个跨洲平行 TEV 在中国及青藏/西北/云贵高原精细省界地图（含海疆线与峰值群体标注）", fontsize=12.8, fontweight="bold", y=0.955)
    save_fig(fig, "FigM1_03_7loci_china_plateau_detail_maps")

# ==============================================================================
# FIGURE 4: PARTIAL RDA BIPLOT + FULL-GENOME 66,082-SV MANHATTAN + EVIDENCE MATRIX
# ==============================================================================
def plot_fig4_rda_manhattan_evidence():
    fig = plt.figure(figsize=(15.5, 10.2))
    gs = gridspec.GridSpec(2, 2, height_ratios=[1.15, 1.0], width_ratios=[1.05, 1.25], wspace=0.20, hspace=0.28)

    # Panel A: Partial RDA Biplot (N=1,505 individuals + 7 climate arrows + 7 Module 1 TEVs)
    ax_a = fig.add_subplot(gs[0, 0])
    for rg in MAJOR_9:
        s = rda_sc[rda_sc["region"] == rg]
        ax_a.scatter(s["RDA1"], s["RDA2"], s=11, alpha=0.58, color=REG_COLORS[rg], label=REG_SHORT[rg], linewidths=0, rasterized=True)
    ax_a.axhline(0, color="#94A3B8", lw=0.6, ls=":")
    ax_a.axvline(0, color="#94A3B8", lw=0.6, ls=":")
    # Climate arrows with clean non-overlapping text offsets
    scale_a = 2.9
    arr_off = {"srad_wettest": (0.18, 0.24), "wind_coldest": (-0.28, -0.32), "bio18": (0.28, -0.18),
               "elev": (-0.18, 0.22), "bio7": (-0.25, 0.16), "bio19": (0.0, -0.25), "vapr_driest": (0.20, -0.24)}
    for _, ar in rda_arr.iterrows():
        x, y = ar["RDA1"] * scale_a, ar["RDA2"] * scale_a
        is_m1_env = ar["id"] in ("bio18", "srad_wettest", "wind_coldest")
        col = "#B91C1C" if is_m1_env else "#334155"
        ax_a.annotate("", xy=(x, y), xytext=(0, 0), arrowprops=dict(arrowstyle="->", color=col, lw=1.6 if is_m1_env else 1.0))
        ox, oy = arr_off.get(ar["id"], (0.15, 0.15))
        ax_a.text(x + ox, y + oy, ar["id"], fontsize=8.0 if is_m1_env else 7.2,
                  fontweight="bold" if is_m1_env else "normal", color=col, ha="center", va="center")
    # Overlay 7 Module 1 loci in scaled species space with explicit non-overlapping offsets
    rda_m1 = rda_m[rda_m["locus"].isin([s["locus"] for s in M1_SPECS])].set_index("locus")
    sp_scale = 2.55 / max(rda_m1[["RDA1", "RDA2"]].abs().to_numpy().max(), 1e-6)
    diam_offs = {
        "SOX5": (10, 6), "ELOVL4": (-50, 8), "HS3ST5": (12, -16),
        "chr1:164.9Mb": (-62, -12), "PSMC3": (10, -10), "PDE1C": (-46, 10), "STARD13": (10, 8),
    }
    for sp in M1_SPECS:
        r = rda_m1.loc[sp["locus"]]
        lx, ly = r["RDA1"] * sp_scale, r["RDA2"] * sp_scale
        ax_a.scatter([lx], [ly], s=68, marker="D", color=sp["alt_col"], edgecolors="black", linewidths=0.8, zorder=10)
        gshort = sp["gene"].split(" ")[0]
        dx, dy = diam_offs.get(gshort, (6, 5))
        ax_a.annotate(gshort, (lx, ly), xytext=(dx, dy), textcoords="offset points",
                      fontsize=7.3, fontweight="bold", color="#111827",
                      bbox=dict(boxstyle="round,pad=0.14", fc="white", ec=sp["alt_col"], lw=0.65, alpha=0.92),
                      arrowprops=dict(arrowstyle="-", color=sp["alt_col"], lw=0.6), zorder=11)
    p1 = rda_ax.loc[rda_ax["axis"] == "RDA1", "prop_constrained"].iloc[0] * 100
    p2 = rda_ax.loc[rda_ax["axis"] == "RDA2", "prop_constrained"].iloc[0] * 100
    ax_a.set_xlabel(f"Partial RDA1 ({p1:.1f}% constrained variance)")
    ax_a.set_ylabel(f"Partial RDA2 ({p2:.1f}% constrained variance)")
    ax_a.set_title("(A) 个体级偏 RDA 排序双标图 (N=1,505, Condition PC1–5) 与模式 1 七位点投射", loc="left", fontsize=9.6, fontweight="bold")
    ax_a.legend(ncol=3, fontsize=7.0, loc="lower left", markerscale=1.4)

    # Panel B: 7 loci x key climate drivers evidence matrix (LFMM2_GC -log10 P)
    ax_b = fig.add_subplot(gs[0, 1])
    key_envs = ["bio18", "bio1", "bio2", "bio10", "bio12", "bio19", "elev", "srad", "srad_warmest", "srad_wettest", "srad_driest", "vapr_driest", "vapr_wettest", "wind_coldest"]
    l_sub = env35[(env35["method"] == "LFMM2_GC") & (env35["environment"].isin(key_envs))]
    piv = l_sub.pivot(index="locus", columns="environment", values="p").reindex(index=[s["locus"] for s in M1_SPECS], columns=key_envs)
    lp_mat = -np.log10(np.clip(piv.to_numpy(dtype=float), 1e-20, 1.0))
    im = ax_b.imshow(lp_mat, cmap="magma_r", aspect="auto", vmin=0, vmax=min(8.5, np.nanmax(lp_mat)))
    ax_b.set_yticks(range(len(M1_SPECS)), [f"{s['locus']}\n{s['gene']}" for s in M1_SPECS], fontsize=7.6)
    ax_b.set_xticks(range(len(key_envs)), key_envs, rotation=32, ha="right", fontsize=7.6)
    for i in range(len(M1_SPECS)):
        for j in range(len(key_envs)):
            v = lp_mat[i, j]
            if np.isfinite(v) and v >= 1.3:
                ax_b.text(j, i, f"{v:.1f}", ha="center", va="center", fontsize=6.8,
                          color="white" if v > 4.2 else "#111827", fontweight="bold" if v >= 3.0 else "normal")
    cb = fig.colorbar(im, ax=ax_b, fraction=0.025, pad=0.02)
    cb.set_label(r"LFMM2_GC $-\log_{10}(P)$", fontsize=8)
    ax_b.set_title(r"(B) 模式 1 七个 TEV 的多环境 LFMM2_GC 关联证据矩阵（数值 = $-\log_{10}P$，≥3.0 粗体）", loc="left", fontsize=9.6, fontweight="bold")

    # Panel C: Full-genome 66,082-SV Partial RDA Manhattan Plot
    ax_c = fig.add_subplot(gs[1, :])
    def chr_k(c):
        return (not str(c).isdigit(), int(c) if str(c).isdigit() else str(c))
    chroms = sorted(rda_m["chrom"].dropna().unique(), key=chr_k)
    offsets, centers = {}, []
    cur = 0.0
    for c in chroms:
        sub = rda_m[rda_m["chrom"] == c]
        mx = float(sub["position"].max())
        offsets[c] = cur
        centers.append((cur + mx * 0.5) / 1e6)
        cur += mx + 4e6
    rda_m["gx"] = (rda_m["position"] + rda_m["chrom"].map(offsets)) / 1e6
    for i, c in enumerate(chroms):
        sub = rda_m[rda_m["chrom"] == c]
        ax_c.scatter(sub["gx"], sub["max_abs_z_all"], s=3.5, color="#94A3B8" if i % 2 == 0 else "#CBD5E1", alpha=0.65, linewidths=0, rasterized=True)
    # 590 RDA candidates
    cand_rda = rda_m[(rda_m["max_abs_z_all"] >= 3.0) & (rda_m["max_abs_r_env"] > 0.2)]
    ax_c.scatter(cand_rda["gx"], cand_rda["max_abs_z_all"], s=11, color="#2563EB", alpha=0.72, linewidths=0, label=f"偏 RDA 候选 SV (n={len(cand_rda)})", zorder=4)
    # Other 22 TEVs
    tev29_set = set(m29["locus"])
    m1_set = {s["locus"] for s in M1_SPECS}
    other22 = rda_m[rda_m["locus"].isin(tev29_set - m1_set)]
    ax_c.scatter(other22["gx"], other22["max_abs_z_all"], s=28, marker="s", color="#D97706", edgecolors="black", linewidths=0.5, label="其余 22 个气候 TEV", zorder=6)
    # Highlight 7 Module 1 TEVs with non-overlapping Manhattan callout offsets
    m1_df = rda_m[rda_m["locus"].isin(m1_set)].set_index("locus")
    manh_offs = {
        "SOX5": (0, 16), "ELOVL4": (24, 18), "HS3ST5": (-26, 20),
        "chr1:164.9Mb": (-18, -24), "PSMC3": (12, 18), "PDE1C": (24, 16), "STARD13": (16, 18),
    }
    for k, sp in enumerate(M1_SPECS):
        r = m1_df.loc[sp["locus"]]
        ax_c.scatter([r["gx"]], [r["max_abs_z_all"]], s=72, marker="D", color="#DC2626", edgecolors="black", linewidths=0.8, zorder=9,
                     label="模式 1 跨洲平行 TEV (n=7)" if k == 0 else None)
        gshort = sp["gene"].split(" ")[0]
        dx, dy = manh_offs.get(gshort, (0, 14))
        ax_c.annotate(f"{gshort} ({sp['env']})", (r["gx"], r["max_abs_z_all"]),
                      xytext=(dx, dy), textcoords="offset points", ha="center", fontsize=7.5, fontweight="bold", color="#991B1B",
                      bbox=dict(boxstyle="round,pad=0.16", fc="#FEF2F2", ec="#DC2626", lw=0.7),
                      arrowprops=dict(arrowstyle="-", color="#DC2626", lw=0.75), zorder=10)
    ax_c.axhline(3.0, color="#DC2626", ls="--", lw=1.0, alpha=0.8, label="|z| = 3.0 阈值")
    keep_chrs = {"1","2","3","4","5","6","7","8","9","10","11","12","14","16","18","20","23","26","30","39"}
    tick_idx = [i for i, c in enumerate(chroms) if str(c) in keep_chrs]
    ax_c.set_xticks([centers[i] for i in tick_idx], [chroms[i] for i in tick_idx], fontsize=7.4)
    ax_c.set_xlabel("GRCg7b 常染色体编号 (39 条常染色体，66,082 个 SV)")
    ax_c.set_ylabel("偏 RDA 最大标准化载荷 |z|")
    ax_c.set_ylim(0, max(rda_m["max_abs_z_all"].max() * 1.12, 6.2))
    ax_c.set_title("(C) 全基因组 66,082 个 SV 偏 RDA 曼哈顿图：精确定位模式 1 七大跨洲平行 TEV", loc="left", fontsize=9.8, fontweight="bold")
    ax_c.legend(loc="upper right", ncol=4, fontsize=7.8)
    ax_c.spines["top"].set_visible(False); ax_c.spines["right"].set_visible(False)

    fig.suptitle("模式 1：全基因组偏 RDA 排序、多环境 LFMM2 证据矩阵与 66,082-SV 曼哈顿全景（对标 SV-GEA-workflow Fig. 3）", fontsize=12.5, fontweight="bold", y=0.975)
    save_fig(fig, "FigM1_04_partial_RDA_and_genome_manhattan")

# ==============================================================================
# FIGURE 5: GENOME-WIDE SV PCA (PC1 vs PC2) CARRIER OVERLAY (2 x 4)
# ==============================================================================
def plot_fig5_pca_carriers():
    fig, axes = plt.subplots(2, 4, figsize=(15.5, 7.6), sharex=True, sharey=True)
    plt.subplots_adjust(wspace=0.10, hspace=0.22)
    # Panel A: Geographic regions on PC1 vs PC2
    ax0 = axes.flat[0]
    for rg in MAJOR_9:
        s = ind[ind["region"] == rg]
        ax0.scatter(s["PC1"], s["PC2"], s=11, alpha=0.72, color=REG_COLORS[rg], label=REG_SHORT[rg], linewidths=0, rasterized=True)
    ax0.set_title("(A) 全群 1,505 只鸡遗传结构 (9 大地理区)", loc="left", fontsize=8.8, fontweight="bold")
    ax0.legend(ncol=2, fontsize=6.4, loc="lower left", markerscale=1.3, handletextpad=0.3, columnspacing=0.6)
    ax0.set_ylabel("SV PC2")

    for idx, sp in enumerate(M1_SPECS):
        ax = axes.flat[idx + 1]
        loc = sp["locus"]
        g0 = ind[ind[loc] == 0]
        g1 = ind[ind[loc] == 1]
        g2 = ind[ind[loc] == 2]
        ax.scatter(g0["PC1"], g0["PC2"], s=8, color="#E2E8F0", alpha=0.55, linewidths=0, label="0/0", rasterized=True)
        ax.scatter(g1["PC1"], g1["PC2"], s=16, color="#F59E0B", alpha=0.85, edgecolors="#78350F", linewidths=0.25, label="0/1", zorder=4)
        ax.scatter(g2["PC1"], g2["PC2"], s=24, color=sp["alt_col"], alpha=0.95, edgecolors="black", linewidths=0.35, label="1/1", zorder=6)
        ax.set_title(f"({chr(66+idx)}) {sp['gene'].split(' ')[0]} ({sp['env']})\n杂合={len(g1)} | 纯合={len(g2)}", loc="left", fontsize=8.6, fontweight="bold")
        if idx == 0:
            ax.legend(loc="lower left", fontsize=7.0, markerscale=1.2)
        if idx + 1 >= 4:
            ax.set_xlabel("SV PC1")
        if (idx + 1) % 4 == 0:
            ax.set_ylabel("SV PC2")

    for ax in axes.flat:
        ax.grid(True, ls=":", alpha=0.35)
        ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)

    fig.suptitle("模式 1 遗传谱系独立性验证：全基因组 SV PCA (PC1 vs PC2) 上的等位基因携带者分布（欧美与青藏/西北分属完全独立谱系簇）", fontsize=11.8, fontweight="bold", y=0.98)
    save_fig(fig, "FigM1_05_PCA_genetic_independence_7loci")

# ==============================================================================
# FIGURES 6–12: FULL-PAGE 6-PANEL CANDIDATE DEEP-DIVE PLATES (1 PER LOCUS, FIG. 4 UPGRADE)
# ==============================================================================
def plot_locus_deep_dive(fig_num, sp):
    loc = sp["locus"]
    env = sp["env"]
    af_col = f"{loc}_af"
    n_col = f"{loc}_n"
    row29 = m29[m29["locus"] == loc].iloc[0]

    fig = plt.figure(figsize=(15.8, 10.7))
    gs = gridspec.GridSpec(3, 3, height_ratios=[1.25, 1.05, 0.96], width_ratios=[1.32, 1.0, 1.02], wspace=0.30, hspace=0.34)

    # --- Panel A: Global Physical Map + Pie Charts + Geodesic Parallel Arcs ---
    ax_a = fig.add_subplot(gs[0, 0:2])
    draw_world_basemap(ax_a, (-110, 146, 3, 60))
    g_ord = groups.sort_values(af_col, ascending=True)
    for r in g_ord.itertuples():
        af = getattr(r, af_col)
        n = getattr(r, n_col)
        rad = 1.20 + 0.27 * math.sqrt(max(n, 4))
        draw_pie_marker(ax_a, r.lon, r.lat, af, rad, alt_col=sp["alt_col"], ref_col="#F8FAFC", zorder=4 + (af if np.isfinite(af) else 0)*3)
    for p1, p2, lbl in sp["arcs"]:
        draw_parallel_arc(ax_a, p1[0], p1[1], p2[0], p2[1], label=lbl, color="#1E3A8A", lw=1.6, label_dy=1.6)
    ax_a.set_title(f"(A) 全球等位基因频率饼图与跨洲平行连线（84 组 / 1,505 只；全群 AF={row29['AF_pct']:.1f}%）", loc="left", fontsize=9.6, fontweight="bold")
    ax_a.set_xlabel("经度 (°E)", fontsize=8); ax_a.set_ylabel("纬度 (°N)", fontsize=8)

    # --- Panel B: China & Plateau Zoom Map (Provinces + Maritime Line) ---
    ax_b = fig.add_subplot(gs[0, 2])
    draw_china_basemap(ax_b, (72, 136, 15, 54))
    sub_cn = groups[groups["lon"].between(72, 136) & groups["lat"].between(15, 54)].sort_values(af_col, ascending=True)
    for r in sub_cn.itertuples():
        af = getattr(r, af_col)
        n = getattr(r, n_col)
        rad = 0.68 + 0.16 * math.sqrt(max(n, 4))
        draw_pie_marker(ax_b, r.lon, r.lat, af, rad, alt_col=sp["alt_col"], ref_col="#F8FAFC", zorder=4 + (af if np.isfinite(af) else 0)*3)
    pk_df = sub_cn[sub_cn["group"].isin(sp["cn_peaks"])].sort_values("lat", ascending=False)
    off_cycle = [(-30, 10), (14, 12), (-28, -14), (16, -14)]
    for pi, pr in enumerate(pk_df.itertuples()):
        af = getattr(pr, af_col)
        dx, dy = off_cycle[pi % len(off_cycle)]
        ax_b.annotate(f"{pr.group}:{af*100:.0f}%", (pr.lon, pr.lat),
                      xytext=(dx, dy), textcoords="offset points", ha="right" if dx < 0 else "left",
                      fontsize=7.1, fontweight="bold", color="#111827",
                      bbox=dict(boxstyle="round,pad=0.14", fc="white", ec=sp["alt_col"], lw=0.65, alpha=0.92),
                      arrowprops=dict(arrowstyle="-", color=sp["alt_col"], lw=0.7), zorder=12)
    ax_b.set_title("(B) 中国及高原省界放大地图", loc="left", fontsize=9.6, fontweight="bold")
    ax_b.set_xlabel("经度 (°E)", fontsize=8)

    # --- Panel C: Climate Gradient Scatter (84 Groups colored by 9 Regions + Linear Trend) ---
    ax_c = fig.add_subplot(gs[1, 0])
    valid_g = groups[groups[af_col].notna()].copy()
    for rg in MAJOR_9:
        sg = valid_g[valid_g["region"] == rg]
        ax_c.scatter(sg[env], sg[af_col] * 100, s=16 + 2.2 * sg[n_col], color=REG_COLORS[rg],
                     alpha=0.85, edgecolors="#1E293B", linewidths=0.45, label=REG_SHORT[rg])
    x_all, y_all = valid_g[env].to_numpy(float), valid_g[af_col].to_numpy(float) * 100
    r_g, p_g = pearsonr(x_all, y_all)
    m_sl, b_in = np.polyfit(x_all, y_all, 1)
    xl = np.linspace(x_all.min(), x_all.max(), 60)
    ax_c.plot(xl, np.clip(m_sl * xl + b_in, 0, 100), color="#111827", ls="--", lw=1.3)
    ax_c.text(0.97, 0.94, f"84组 r = {r_g:+.2f} (P = {p_g:.1e})\n个体偏RDA r = {row29['signed_r_best_env']:+.2f}, z = {row29['z']:.2f}",
              transform=ax_c.transAxes, ha="right", va="top", fontsize=7.6, fontweight="bold",
              bbox=dict(boxstyle="round,pad=0.25", fc="#F8FAFC", ec="#CBD5E1"))
    ax_c.set_xlabel(sp["env_cn"])
    ax_c.set_ylabel("群体 ALT 等位基因频率 (%)")
    ax_c.set_ylim(-4, min(105, max(y_all.max() * 1.18, 25)))
    ax_c.set_title("(C) 84 个环境组气候梯度–频率响应（色标=大区，点大小∝n）", loc="left", fontsize=9.3, fontweight="bold")
    ax_c.legend(ncol=3, fontsize=6.4, loc="upper left" if sp["sign"] > 0 else "lower left", markerscale=0.75, handletextpad=0.2, columnspacing=0.5)
    ax_c.grid(True, ls=":", alpha=0.35); ax_c.spines["top"].set_visible(False); ax_c.spines["right"].set_visible(False)

    # --- Panel D: SV PCA Carrier Distribution ---
    ax_d = fig.add_subplot(gs[1, 1])
    g0, g1, g2 = ind[ind[loc] == 0], ind[ind[loc] == 1], ind[ind[loc] == 2]
    ax_d.scatter(g0["PC1"], g0["PC2"], s=8, color="#E2E8F0", alpha=0.55, linewidths=0, label=f"0/0 ({len(g0)})", rasterized=True)
    ax_d.scatter(g1["PC1"], g1["PC2"], s=17, color="#F59E0B", alpha=0.85, edgecolors="#78350F", linewidths=0.25, label=f"0/1 ({len(g1)})", zorder=4)
    ax_d.scatter(g2["PC1"], g2["PC2"], s=26, color=sp["alt_col"], alpha=0.95, edgecolors="black", linewidths=0.35, label=f"1/1 ({len(g2)})", zorder=6)
    ax_d.set_xlabel("SV PC1"); ax_d.set_ylabel("SV PC2")
    ax_d.set_title("(D) 全基因组 SV PCA 携带者遗传谱系分布", loc="left", fontsize=9.3, fontweight="bold")
    ax_d.legend(fontsize=7.3, loc="lower left")
    ax_d.grid(True, ls=":", alpha=0.35); ax_d.spines["top"].set_visible(False); ax_d.spines["right"].set_visible(False)

    # --- Panel E: 9-Major-Region AF Bar Chart (Colored by Climate Concordance) ---
    ax_e = fig.add_subplot(gs[1, 2])
    reg_afs, reg_cols_bar, reg_lbls = [], [], []
    for rg in MAJOR_9:
        sg = groups[groups["region"] == rg]
        tot_n = sg[n_col].sum()
        tot_alt = (sg[af_col].fillna(0) * 2 * sg[n_col]).sum()
        raf = (tot_alt / (2 * tot_n) * 100) if tot_n > 0 else 0
        z_c = float(rcp.loc[rg, f"{env}_z"])
        concord = (z_c * sp["sign"]) > 0
        reg_afs.append(raf)
        reg_cols_bar.append(sp["alt_col"] if concord else "#94A3B8")
        reg_lbls.append(f"{REG_SHORT[rg]} ({z_c:+.1f})")
    y_pos = np.arange(len(MAJOR_9))
    ax_e.barh(y_pos, reg_afs, color=reg_cols_bar, edgecolor="#1E293B", linewidth=0.45)
    for yi, v in enumerate(reg_afs):
        ax_e.text(v + max(reg_afs) * 0.02, yi, f"{v:.1f}%", va="center", fontsize=7.2, fontweight="bold")
    ax_e.set_yticks(y_pos, reg_lbls, fontsize=7.4)
    ax_e.invert_yaxis()
    ax_e.set_xlim(0, max(reg_afs) * 1.24)
    ax_e.set_xlabel("区域等位基因频率 (%)")
    ax_e.set_title("(E) 9 大地理区 AF（彩条=气候同向，括号=气候Z值）", loc="left", fontsize=9.0, fontweight="bold")
    ax_e.spines["top"].set_visible(False); ax_e.spines["right"].set_visible(False)

    # --- Panel F (bottom left + middle): Regional +-350kb Manhattan + LD r2 (inset colorbar!) + Ensembl GRCg7b Gene Track ---
    gs_sub = gridspec.GridSpecFromSubplotSpec(2, 1, subplot_spec=gs[2, 0:2], height_ratios=[2.0, 1.05], hspace=0.05)
    ax_f1 = fig.add_subplot(gs_sub[0])
    ax_f2 = fig.add_subplot(gs_sub[1], sharex=ax_f1)
    nb = reg_ld[reg_ld["focal_locus"] == loc].copy()
    nb["pos_mb"] = nb["pos"] / 1e6
    pos_mb = sp["pos"] / 1e6
    nb_v = nb[nb["rda_max_z"].notna()].copy()
    sc_ld = ax_f1.scatter(nb_v["pos_mb"], nb_v["rda_max_z"], c=nb_v["r2"].fillna(0), cmap="plasma_r",
                          vmin=0, vmax=1, s=24, edgecolors="#1E293B", linewidths=0.35, zorder=4)
    f_row = nb_v[nb_v["neighbor_locus"] == loc]
    if not f_row.empty:
        ax_f1.scatter(f_row["pos_mb"], f_row["rda_max_z"], s=95, marker="D", color="#DC2626", edgecolors="black", linewidths=0.9, zorder=8, label=f"目标 TEV ({loc})")
    ax_f1.axvline(pos_mb, color="#DC2626", ls="--", lw=1.0, alpha=0.85)
    ax_f1.axhline(3.0, color="#64748B", ls=":", lw=0.8)
    # Sleek horizontal inset colorbar inside top-left of ax_f1 -> guarantees 0px misalignment & 0 overlap with Panel G!
    cax = ax_f1.inset_axes([0.02, 0.78, 0.17, 0.10])
    cb_ld = fig.colorbar(sc_ld, cax=cax, orientation="horizontal")
    cb_ld.set_ticks([0.0, 0.5, 1.0])
    cb_ld.ax.tick_params(labelsize=6.5, pad=1)
    ax_f1.text(0.20, 0.83, "配对 LD r²", transform=ax_f1.transAxes, va="center", ha="left", fontsize=7.2, fontweight="bold", color="#334155")
    ax_f1.set_ylabel("偏 RDA |z|")
    ax_f1.set_ylim(0, max(float(nb_v["rda_max_z"].max()) * 1.18, 4.8))
    ax_f1.set_title(f"(F) Chr{sp['chrom']} 局部关联峰、配对剂量 LD (r²) 与 Ensembl GRCg7b 基因结构（±350 kb）", loc="left", fontsize=9.2, fontweight="bold")
    ax_f1.legend(loc="upper right", fontsize=7.4)
    ax_f1.tick_params(labelbottom=False)
    ax_f1.spines["top"].set_visible(False); ax_f1.spines["right"].set_visible(False)

    # Gene track in ax_f2 (aligned to exact same x-width as ax_f1!)
    ax_f1.set_xlim(pos_mb - 0.35, pos_mb + 0.35)
    g_loc = gtf[gtf["focal_locus"] == loc]
    genes_only = g_loc[g_loc["feature"] == "gene"].drop_duplicates("gene_id").sort_values("start")
    genes_in = genes_only[(genes_only["end"] / 1e6 >= pos_mb - 0.35) & (genes_only["start"] / 1e6 <= pos_mb + 0.35)]
    dense_mode = len(genes_in) > 10
    exons_only = g_loc[g_loc["feature"] == "exon"]
    ax_f2.axvline(pos_mb, color="#DC2626", ls="--", lw=1.0, alpha=0.85)
    lanes = []
    for gr in genes_in.itertuples():
        is_pc = gr.biotype == "protein_coding"
        if dense_mode and not is_pc:
            continue
        gs_mb, ge_mb = gr.start / 1e6, gr.end / 1e6
        lane_i = 0
        while lane_i < len(lanes) and lanes[lane_i] > gs_mb - 0.055:
            lane_i += 1
        if lane_i == len(lanes):
            lanes.append(ge_mb)
        else:
            lanes[lane_i] = ge_mb
        if lane_i >= 4:
            continue
        y_l = -lane_i * 1.05
        col_g = "#1D4ED8" if is_pc else "#64748B"
        ax_f2.plot([max(gs_mb, pos_mb-0.35), min(ge_mb, pos_mb+0.35)], [y_l, y_l], color=col_g, lw=1.6 if is_pc else 1.0)
        ex_g = exons_only[exons_only["gene_id"] == gr.gene_id]
        for er in ex_g.itertuples():
            es_mb, ee_mb = er.start / 1e6, er.end / 1e6
            if ee_mb < pos_mb - 0.35 or es_mb > pos_mb + 0.35:
                continue
            ax_f2.add_patch(Rectangle((es_mb, y_l - 0.22), max(ee_mb - es_mb, 0.002), 0.44, facecolor=col_g, edgecolor="none"))
        lbl_g = gr.gene_name if not str(gr.gene_name).startswith("ENSGALG") else f"lnc:{str(gr.gene_name)[-5:]}"
        arr = " →" if gr.strand == "+" else " ←"
        xm = 0.5 * (max(gs_mb, pos_mb - 0.34) + min(ge_mb, pos_mb + 0.34))
        ax_f2.text(xm, y_l + 0.26, lbl_g + arr, ha="center", va="bottom", fontsize=6.5,
                   fontweight="bold" if is_pc else "normal", color=col_g)
    ax_f2.set_ylim(-max(len(lanes), 2) * 1.05 + 0.15, 0.95)
    ax_f2.set_yticks([])
    ax_f2.set_xlabel(f"Chr {sp['chrom']} 基因组坐标 (Mb，以 {loc} 为中心 ±350 kb)")
    ax_f2.spines["top"].set_visible(False); ax_f2.spines["right"].set_visible(False); ax_f2.spines["left"].set_visible(False)

    # --- Panel G (bottom right): Multi-Environment LFMM2_GC Forest Plot (beta +/- 95% CI, exact Fig4_candidate[1,1] style) ---
    ax_g = fig.add_subplot(gs[2, 2])
    l_loc = env35[(env35["method"] == "LFMM2_GC") & (env35["locus"] == loc)].dropna(subset=["p", "beta"]).copy()
    top_e = l_loc.nsmallest(8, "p").sort_values("beta")
    y_e = np.arange(len(top_e))
    xerr_lo = np.maximum(top_e["beta"] - top_e["ci95_lo"], 0)
    xerr_hi = np.maximum(top_e["ci95_hi"] - top_e["beta"], 0)
    cols_e = [sp["alt_col"] if e == env else "#276493" for e in top_e["environment"]]
    for yi, (_, er), ec, lo, hi in zip(y_e, top_e.iterrows(), cols_e, xerr_lo, xerr_hi):
        ax_g.errorbar(er["beta"], yi, xerr=[[lo], [hi]], fmt="o", color=ec, ecolor=ec, ms=4.8, elinewidth=1.3, capsize=2.5)
    ax_g.axvline(0, color="#64748B", ls=":", lw=0.9)
    ax_g.set_yticks(y_e, [f"{e} (p={p:.1e})" for e, p in zip(top_e["environment"], top_e["p"])], fontsize=7.0)
    ax_g.set_xlabel("LFMM2_GC 效应值 β ± 95% CI (每 SD 环境变化)")
    ax_g.set_title("(G) Top-8 气候因子 LFMM2_GC 效应森林图", loc="left", fontsize=9.1, fontweight="bold")
    ax_g.spines["top"].set_visible(False); ax_g.spines["right"].set_visible(False)

    fig.suptitle(f"{loc} | {sp['gene']} · {sp['te']} · 主导气候 {env}（跨洲平行适应深度图谱，对标 SV-GEA-workflow Fig. 4）",
                 fontsize=12.0, fontweight="bold", y=0.975)
    stem_gene = sp["gene"].split(" ")[0].replace(":", "_").replace(".", "p")
    save_fig(fig, f"FigM1_{fig_num:02d}_locus_{stem_gene}_{loc}")

if __name__ == "__main__":
    plot_fig1_climate_maps()
    plot_fig2_7loci_world_overview()
    plot_fig3_7loci_china_detail()
    plot_fig4_rda_manhattan_evidence()
    plot_fig5_pca_carriers()
    for i, sp in enumerate(M1_SPECS, start=6):
        plot_locus_deep_dive(i, sp)
    print("ALL 12 MODULE 1 FIGURES GENERATED SUCCESSFULLY!")
