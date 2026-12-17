import csv
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager

import argparse
SCRIPT_DIR = Path(__file__).resolve().parent
MODULE_DIR = SCRIPT_DIR.parent
_ap = argparse.ArgumentParser(description="Generate cross-regional 9-region AF heatmap & 6-locus parallel showcase charts.")
_ap.add_argument("--data-dir", type=Path, default=MODULE_DIR / "example_data")
_ap.add_argument("--out-dir", type=Path, default=MODULE_DIR / "output_py/charts")
_args = _ap.parse_args()
BASE = _args.data_dir
OUT = _args.data_dir
CHARTS = _args.out_dir
CHARTS.mkdir(parents=True, exist_ok=True)

for fp in [
    "/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc",
    "/usr/share/fonts/truetype/arphic/uming.ttc",
]:
    if Path(fp).exists():
        font_manager.fontManager.addfont(fp)
        plt.rcParams["font.family"] = font_manager.FontProperties(fname=fp).get_name()
        break
plt.rcParams["axes.unicode_minus"] = False

afm = pd.read_csv(BASE / "tev29_region_af_matrix.tsv", sep="\t")
rcp = pd.read_csv(BASE / "region_climate_profiles.tsv", sep="\t").set_index("region")
m29 = pd.read_csv(OUT / "tev29_full_annotated_table.tsv", sep="\t", dtype={"chrom": str})
par = pd.read_csv(BASE / "tev29_parallel_region_enrichment.tsv", sep="\t")

# Order the 9 major regions (n >= 20) geographically from West/Cold/High to South/Hot/Wet
major_order = [
    "北美温带(NA)",
    "欧洲温带/地中海(EU)",
    "西北干旱/黄土高原(NW)",
    "青藏高原(>2800m)",
    "华北/东北温带(NC)",
    "云贵/横断高原(YG)",
    "华中/华东/西南盆地(EC)",
    "华南/岭南湿热区(SC)",
    "东南亚/滇南热带(SEA)",
]
short_reg = {
    "北美温带(NA)": "北美\n(n=81)",
    "欧洲温带/地中海(EU)": "欧洲\n(n=58)",
    "西北干旱/黄土高原(NW)": "西北高原\n(n=92)",
    "青藏高原(>2800m)": "青藏高原\n(n=265)",
    "华北/东北温带(NC)": "华北东北\n(n=208)",
    "云贵/横断高原(YG)": "云贵高原\n(n=273)",
    "华中/华东/西南盆地(EC)": "华中华东\n(n=314)",
    "华南/岭南湿热区(SC)": "华南湿热\n(n=137)",
    "东南亚/滇南热带(SEA)": "东南亚滇南\n(n=59)",
}

# Re-evaluate major-region (n>=20) parallel status cleanly for each of the 29 loci
merged = m29[["rank_no", "locus", "gene_context", "other_within_50kb", "dominant_superfamily", "sv_type", "sv_len_bp", "qc_tier", "best_env_r", "signed_r_best_env", "AF_pct"]].merge(
    afm[["locus"] + major_order], on="locus", how="left"
).merge(
    par[["locus", "dist_AB_km", "pc_dist_AB", "all_enriched_regions"]], on="locus", how="left"
)

# ==============================================================================
# CHART 3: 29 TEV x 9 Major Geographic Regions Allele Frequency Heatmap (with climate-concordant stars)
# ==============================================================================
mat = merged[major_order].to_numpy(dtype=float)
# Row-normalize for color contrast while displaying exact AF% in cells!
row_max = np.maximum(mat.max(axis=1, keepdims=True), 1.0)
mat_norm = mat / row_max

row_labels = []
for _, r in merged.iterrows():
    g = str(r["gene_context"]).split("[")[0].split("(")[0].strip()
    if g.startswith("ENSGALG"):
        g = g[-7:]
    if "BCO2" in str(r["other_within_50kb"]):
        g = "PTS/BCO2"
    elif "ACSL4" in str(r["other_within_50kb"]):
        g = "TMEM164/ACSL4"
    elif "ANGPT2" in str(r["other_within_50kb"]):
        g = "MCPH1/ANGPT2"
    elif "CD99" in str(r["other_within_50kb"]):
        g = "lncRNA/CD99"
    sgn = "+" if r["signed_r_best_env"] >= 0 else "-"
    row_labels.append(f"#{int(r['rank_no']):02d} {r['locus']} | {g} ({r['best_env_r']}{sgn})")

fig, ax = plt.subplots(figsize=(11.8, 9.2))
im = ax.imshow(mat_norm, cmap="YlGnBu", vmin=0.0, vmax=1.0, aspect="auto")
ax.set_yticks(np.arange(len(row_labels)))
ax.set_yticklabels(row_labels, fontsize=7.6)
ax.set_xticks(np.arange(len(major_order)))
ax.set_xticklabels([short_reg[c] for c in major_order], fontsize=8.3, fontweight="bold")
ax.xaxis.tick_top()

for i, (_, r) in enumerate(merged.iterrows()):
    be = r["best_env_r"]
    exp_s = 1 if r["signed_r_best_env"] >= 0 else -1
    gaf = float(r["AF_pct"])
    for j, reg in enumerate(major_order):
        val = mat[i, j]
        z_clim = float(rcp.loc[reg, f"{be}_z"])
        clim_ok = (z_clim * exp_s) > 0.0
        # Mark high-AF cells that are ALSO climate-concordant with a star
        is_enr = (val >= max(5.5, 1.25 * gaf)) if gaf <= 35 else (val >= gaf + 6.0)
        txt = f"{val:.0f}%" + ("*" if (is_enr and clim_ok and "QC警示" not in r["qc_tier"]) else "")
        if val >= 1.0:
            ax.text(j, i, txt, ha="center", va="center", fontsize=6.6,
                    color="white" if mat_norm[i, j] >= 0.62 else "#111111",
                    fontweight="bold" if (is_enr and clim_ok) else "normal")

prev_env = merged["best_env_r"].iloc[0]
for i in range(1, len(merged)):
    if merged["best_env_r"].iloc[i] != prev_env:
        ax.axhline(i - 0.5, color="#B91C1C", lw=1.0, ls="--", alpha=0.65)
        prev_env = merged["best_env_r"].iloc[i]

cbar = plt.colorbar(im, ax=ax, fraction=0.024, pad=0.02)
cbar.set_label("行内相对频率（该区 AF / 该位点最高区 AF）", fontsize=8.3)
ax.set_title("29 个 TEV 在 9 大地理区域的等位基因频率热图（* 表示高频富集且气候条件同向一致）", fontsize=10.8, fontweight="bold", pad=28)
plt.tight_layout()
fig.savefig(CHARTS / "chart3_tev29_9region_af_heatmap.png", dpi=300, bbox_inches="tight")
plt.close(fig)

# ==============================================================================
# CHART 4: Showcase of 6 Flagship Cross-Region Parallel Adaptation TEVs (AF vs Climate)
# ==============================================================================
showcase = [
    ("SV000026536_A1", "SOX5 (7.5kb RSV INS)", "bio18", "最热季降水 bio18 (mm)"),
    ("SV000019070_A1", "ELOVL4 (3.0kb ERV3 INS)", "bio18", "最热季降水 bio18 (mm)"),
    ("SV000070261_A1", "TMEM164/ACSL4 (7.5kb RSV INS)", "bio18", "最热季降水 bio18 (mm)"),
    ("SV000017235_A1", "PARK2 (4.2kb ERV2 INS)", "elev", "区域均值海拔 elev (m)"),
    ("SV000055786_A1", "PTS/BCO2 (201bp CR1 DEL)", "bio19", "最冷季降水 bio19 (mm)"),
    ("SV000050372_A1", "PSMC3 (53bp CR1 DEL)", "srad_wettest", "最湿季辐射 srad_w (W/m²)"),
]
reg_colors = {
    "北美温带(NA)": "#1F77B4", "欧洲温带/地中海(EU)": "#FF7F0E", "西北干旱/黄土高原(NW)": "#8C564B",
    "青藏高原(>2800m)": "#9467BD", "华北/东北温带(NC)": "#7F7F7F", "云贵/横断高原(YG)": "#17BECF",
    "华中/华东/西南盆地(EC)": "#BCBD22", "华南/岭南湿热区(SC)": "#D62728", "东南亚/滇南热带(SEA)": "#2CA02C",
}
short_lbl = {
    "北美温带(NA)": "北美", "欧洲温带/地中海(EU)": "欧洲", "西北干旱/黄土高原(NW)": "西北",
    "青藏高原(>2800m)": "青藏", "华北/东北温带(NC)": "华北", "云贵/横断高原(YG)": "云贵",
    "华中/华东/西南盆地(EC)": "华东", "华南/岭南湿热区(SC)": "华南", "东南亚/滇南热带(SEA)": "东南亚",
}

fig, axes = plt.subplots(2, 3, figsize=(12.2, 6.8))
for ax, (loc, title, env_k, xlabel) in zip(axes.flat, showcase):
    row = afm[afm["locus"] == loc].iloc[0]
    xs = [float(rcp.loc[reg, f"{env_k}_mean"]) for reg in major_order]
    ys = [float(row[reg]) for reg in major_order]
    cs = [reg_colors[reg] for reg in major_order]
    sz = [max(35, float(rcp.loc[reg, "n_ind"]) * 0.42) for reg in major_order]
    ax.scatter(xs, ys, s=sz, c=cs, alpha=0.88, edgecolors="#222222", linewidths=0.6)
    # Trend line
    if np.std(xs) > 0:
        m_s, b_s = np.polyfit(xs, ys, 1)
        xline = np.linspace(min(xs), max(xs), 50)
        ax.plot(xline, m_s * xline + b_s, color="#555555", ls="--", lw=1.0, alpha=0.65)
    for x0, y0, reg in zip(xs, ys, major_order):
        if loc == "SV000017235_A1":
            # Avoid overlapping cluster of 6 low-elevation zero-AF regions
            if reg in ("青藏高原(>2800m)", "西北干旱/黄土高原(NW)"):
                off = (-18, 6) if reg == "青藏高原(>2800m)" else (5, 4)
                ax.annotate(short_lbl[reg], (x0, y0), xytext=off, textcoords="offset points", fontsize=7.8, fontweight="bold", color="#222222")
            continue
        if loc == "SV000070261_A1" and reg in ("西北干旱/黄土高原(NW)", "欧洲温带/地中海(EU)", "北美温带(NA)"):
            if reg == "西北干旱/黄土高原(NW)":
                ax.annotate("西北/欧洲", (x0, y0), xytext=(4, 5), textcoords="offset points", fontsize=7.2, fontweight="bold", color="#222222")
            elif reg == "北美温带(NA)":
                ax.annotate("北美", (x0, y0), xytext=(4, -9), textcoords="offset points", fontsize=7.2, fontweight="bold", color="#222222")
            continue
        if loc == "SV000050372_A1" and reg in ("华南/岭南湿热区(SC)", "东南亚/滇南热带(SEA)", "华中/华东/西南盆地(EC)"):
            offs = {"华南/岭南湿热区(SC)": (-22, -9), "东南亚/滇南热带(SEA)": (5, -8), "华中/华东/西南盆地(EC)": (5, 4)}
            ax.annotate(short_lbl[reg], (x0, y0), xytext=offs[reg], textcoords="offset points", fontsize=7.2, fontweight="bold", color="#222222")
            continue
        if y0 >= max(ys) * 0.25 or reg in ("青藏高原(>2800m)", "欧洲温带/地中海(EU)", "北美温带(NA)", "华南/岭南湿热区(SC)", "东南亚/滇南热带(SEA)", "西北干旱/黄土高原(NW)"):
            off = (-18, 5) if (loc == "SV000070261_A1" and reg == "华南/岭南湿热区(SC)") else (4, 3)
            ax.annotate(short_lbl[reg], (x0, y0), xytext=off, textcoords="offset points", fontsize=7.4, fontweight="bold", color="#222222")
    if loc == "SV000017235_A1":
        ax.annotate("其余 7 个低/中海拔大区\n(AF 均 ≤ 0.6%)", xy=(300, 0.25), xytext=(1100, 2.2),
                    arrowprops=dict(arrowstyle="->", color="#555555", lw=0.8),
                    fontsize=7.3, color="#333333", bbox=dict(boxstyle="round,pad=0.25", fc="#F8FAFC", ec="#CBD5E1"))
    ax.set_title(f"{loc}\n{title}", fontsize=9.0, fontweight="bold", pad=5)
    ax.set_xlabel(xlabel, fontsize=8.0)
    ax.set_ylabel("区域等位基因频率 (%)", fontsize=8.0)
    ax.grid(True, ls=":", alpha=0.35)
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)

plt.suptitle("代表性跨大区平行气候富集 TEV：9 大区域气候均值 vs 等位基因频率（点面积反映区域样本量）", fontsize=11, fontweight="bold", y=0.99)
plt.tight_layout(rect=[0, 0, 1, 0.96])
fig.savefig(CHARTS / "chart4_parallel_showcase_6loci.png", dpi=300, bbox_inches="tight")
plt.close(fig)
print("Generated chart3 and chart4 cleanly.")
