import json
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
import openpyxl
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
from openpyxl.utils import get_column_letter

import argparse
SCRIPT_DIR = Path(__file__).resolve().parent
MODULE_DIR = SCRIPT_DIR.parent
_ap = argparse.ArgumentParser(description="Build TEV29 summary charts, formatted Excel table, and Markdown report.")
_ap.add_argument("--data-dir", type=Path, default=MODULE_DIR / "example_data")
_ap.add_argument("--out-dir", type=Path, default=MODULE_DIR / "output_py/tev29_deliverables")
_args = _ap.parse_args()
BASE = _args.data_dir
OUT = _args.out_dir
CHARTS = OUT / "charts"
CHARTS.mkdir(parents=True, exist_ok=True)

# Chinese font setup for matplotlib
for fp in [
    "/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc",
    "/usr/share/fonts/truetype/arphic/uming.ttc",
]:
    if Path(fp).exists():
        font_manager.fontManager.addfont(fp)
        plt.rcParams["font.family"] = font_manager.FontProperties(fname=fp).get_name()
        break
plt.rcParams["axes.unicode_minus"] = False

df = pd.read_csv(BASE / "tev29_master_merged.tsv", sep="\t", dtype={"chrom": str})

# Bespoke expert annotations & QC tiering for each of the 29 TEVs
BIO_NOTES = {
    "SV000026536_A1": ("Tier1-明星候选", "7.5 kb 完整 ALV-E/RSV 前病毒插入 SOX5 内含子；SOX5 为鸡豆冠形态与散热/防冻伤经典基因；在近 5,000 m 西藏藏鸡 (44%–60%) 及高纬群体高频富集，与最热季降水呈强负相关 (r=-0.35)，极具 LTR 顺式调控验证价值。"),
    "SV000019070_A1": ("Tier1-明星候选", "3.0 kb 完整型 LTR/ERV3 (GGERVL-A-int) 插入，位于超长链脂肪酸延长酶 ELOVL4 上游 9.9 kb 启动子/增强子区；在 1,600–4,864 m 中高海拔冷凉区高频，关联膜脂流动性与低温适应。"),
    "SV000058487_A1": ("Tier1-高置信", "58 bp LINE/CR1-G 缺失位于组蛋白甲基转移酶 KMT2C 内含子；全群高频多态 (AF 66.1%，覆盖 82/84 组)，在温暖湿润东亚低地近固定 (97%–100%)，提示表观遗传染色质重塑参与湿热适应。"),
    "SV000073774_A1": ("Tier2-良好", "63 bp LINE/CR1-Y4 缺失，紧邻 lncRNA 下游 0.4 kb 及蛋白编码基因下游 13.1 kb；集中在华南沿海湿热区 (E072 44.2%)，与最热季降水正相关 (r=+0.244)。"),
    "SV000018242_A1": ("Tier2-良好", "122 bp DNA/TcMar (Mariner1b_GG) 缺失，距硫酸乙酰肝素修饰酶 HS3ST5 上游 22.6 kb；广布 53 组，在 4,586–4,954 m 西藏高海拔群体最高频 (38%–50%)。"),
    "SV000070261_A1": ("Tier1-明星候选", "7.5 kb 完整 ALV-E/RSV 前病毒插入 TMEM164 内含子，紧邻长链脂酰 CoA 合成酶 ACSL4 (上游 14.7 kb) 及 Yuan 2026 明星基因 NXT2 (58.8 kb)；遍布 48 组，呈清晰华南湿热渐变梯度 (贵州/广西/广东 45%–55%，r_bio1=+0.282, r_lat=-0.272)。"),
    "SV000033590_A1": ("Tier2-良好", "100 bp LTR/ERV3 (GGLTR3E1_LTR) 插入，全群 84 组广布 (AF 42.8%)，位于远端基因间区 (距最近 snoRNA 94.1 kb)，可能作为远端增强子或与邻近适应位点连锁。"),
    "SV000037322_A1": ("Tier1-需核查伴生对", "5.4 kb 截短型 RSV_INT 插入 (RDA z=4.80 全表最高)，位于蛋白编码基因 ENSGALG00010018616 上游 1.8 kb 启动子区；在赣南/湘南冬雨区高频 (E076 95%, E067 85%)。注意距其 9.3 kb 上游存在 7.5 kb 参考 RSV 缺失 (SV000037321_A1)，建议长读长核查局部单倍型。"),
    "SV000055786_A1": ("Tier1-明星候选", "201 bp LINE/CR1L 缺失直接落入 PTS 外显子/UTR，且距著名类胡萝卜素/黄皮肤与抗氧化基因 BCO2 仅 0.5 kb！全群高频广布 (AF 40.9%, 80 组)，与最冷季降水强负相关 (r=-0.307)，LFMM 同时命中 9 个降水与风速因子。"),
    "SV000018589_A1": ("Tier2-良好", "147 bp DNA/PIF-Harbinger 插入，全群 82 组广布 (AF 40.2%)，位于基因间区 (距最近 lncRNA 58.4 kb)，与最冷季降水负相关 (r=-0.249)。"),
    "SV000010743_A1": ("QC警示-低频", "883 bp LINE/CR1 缺失位于鸡核心免疫微染色体 chr16 (MHC 区域，8–25 kb 内密集分布 4 个蛋白编码基因)；但全群频率极低 (AF 0.33%，仅 10 杂合/0 纯合，主要在 E011)，需防单群体混杂。"),
    "SV000019624_A1": ("QC警示-仅2组", "63 bp LTR/ERV3 插入落入 MCPH1 内含子并紧邻血管生成素 ANGPT2 (4.7 kb)，虽在 LFMM 命中 23 个环境，但仅存在于 2/84 组 (E004 与 E011 各 100% 纯合固定)，极易受群体特异漂变混杂，不宜直接当气候主证据。"),
    "SV000022939_A1": ("QC警示-全杂合", "22,846 bp 大型 LINE/CR1 缺失，距线粒体嵴蛋白 CHCHD3 40.4 kb；但 1,490 个携带者全部呈杂合 (AF 49.50%, 0 纯合)，属典型片段重复/高重复区图分型假杂合特征，须经长读长测序深度复核。"),
    "SV000035208_A1": ("Tier1-明星候选", "6.2 kb 全长 LTR/ERV2 (GGERVK1-int) 插入直接落入 HSP90 分子伴侣协同蛋白 CHORDC1 与 NAALAD2 内含子；直接关联年温差 bio7 (z=3.84)，与细胞热休克/冷应激蛋白稳态机制高度吻合。"),
    "SV000036823_A1": ("Tier1-高原集群", "217 bp LINE/CR1-B2 缺失 (RDA z=4.77 全表第二)，距 PLEKHB2 下游 11.2 kb；精准富集于 4,791–4,954 m 西藏高海拔藏鸡，LFMM 同步命中冬季严寒与干燥因子。"),
    "SV000024709_A1": ("Tier1-高原集群", "767 bp DNA/TcMar (Mariner1b_GG) 缺失直接落入 SWI/SNF 染色质重塑亚基 ARID2 内含子 (RDA z=4.67)；高度一致富集于西藏三大 4,586–4,954 m 群体 (E016 35.3%, E019 34.2%, E017 33.3%)，LFMM 命中 8 个寒冷/辐射/干燥因子。"),
    "SV000031736_A1": ("Tier2-高原集群", "70 bp LTR/ERV3 (ENS1B_LTR) 插入 (z=4.35)，位于 lncRNA 上游 33.2 kb；集中于高海拔山区 (E050 33.3%, 林芝 E022 32.1%, 西藏 E019 23.7%)；注：63 携带者全为杂合，建议核查分型。"),
    "SV000063514_A1": ("Tier2-高原集群", "717 bp LINE/CR1 缺失 (z=4.04)，广布 44 组并在西藏 4,586–4,954 m 群体达峰值 (33%–44%)；位于远端基因间区 (最近基因 182.4 kb)。"),
    "SV000017235_A1": ("Tier1-明星候选", "4.2 kb 全长 LTR/ERV2 (EAVHP_INT) 插入直接落入线粒体自噬核心基因 PARK2 (PRKN) 内含子！精准富集于 3,722–4,954 m 西藏高原群体 (E016 26.5%, E017 25.0%, E022 15.4%)，完美契合高原低氧与线粒体氧化应激保护机制。"),
    "SV000019495_A1": ("Tier1-高原集群", "6.3 kb 全长 LTR/ERV3 (Kronos_INT) 插入，位于 RNA 剪接调控因子 KHDRBS2 上游 24.1 kb；同样精准富集于西藏高海拔群体 (E016 26.5%, E022 25.0%, E019 18.4%)，LFMM 命中 4 个严寒干燥因子。"),
    "SV000030864_A1": ("Tier1-高原集群", "6.3 kb 全长 LTR/ERV3 (Kronos_INT) 插入直接砸入 lncRNA (ENSGALG00010003217) 外显子/UTR，距免疫粘附分子 CD99 上游 26.0 kb；精准富集于西藏 3,722–4,954 m 群体 (E017 33.3%, E016 26.5%)。"),
    "SV000039840_A1": ("Tier1-高置信", "95 bp DNA/Mutator 缺失，位于微染色体 chr19 基因密集区 (1.3–9.0 kb 内紧邻 4 个蛋白编码基因)；广布 69 组 (AF 20.9%)，在云南高海拔群体 100% 固定，r_elev=+0.341，LFMM 跨 15 个环境强显著。"),
    "SV000059621_A1": ("Tier2-良好", "101 bp LINE/CR1-C 插入，广布 81 组 (AF 60.7%)，位于两个 lncRNA 之间 (9.5–12.7 kb)，与海拔及冬季低温相关。"),
    "SV000034200_A1": ("Tier1-高置信", "1,359 bp LINE/CR1_GG 插入直接落入 RhoGAP 信号调控基因 STARD13 内含子 (距下游蛋白编码基因 14.7 kb)；广布 51 组 (AF 8.9%)，与最湿季辐射负相关 (r=-0.221)。"),
    "SV000050372_A1": ("Tier1-高置信", "53 bp LINE/CR1_GG 缺失直接落入 26S 蛋白酶体亚基 PSMC3 内含子，且 3.1 kb 下游为神经肌肉接头蛋白 RAPSN、16.5 kb 为 RNA 结合蛋白 CELF1；广布 82 组 (AF 25.5%)，参与蛋白质稳态与辐射/热应激修复。"),
    "SV000009020_A1": ("Tier1-高置信", "699 bp LINE/CR1-C4 插入直接落入发育粘附蛋白 PRTG (Protogenin) 内含子；全群 84 组广布 (AF 54.5%)，与最干季水汽压负相关 (r=-0.263)，在干燥高原区高频。"),
    "SV000036779_A1": ("Tier1-明星候选", "228 bp LINE/CR1-C4 插入落入免疫负调控磷酸酶 INPP5D (SHIP1) 内含子，且距自噬基因 ATG16L2 上游仅 9.8 kb；全群 84 组广布 (AF 72.0%)，与最干季水汽压正相关 (r=+0.228)，关联气候相关的免疫与自噬适应。"),
    "SV000063815_A1": ("Tier2-良好", "660 bp DNA/hAT-Charlie (Charlie-Galluhop) 缺失，全群 82 组广布 (AF 44.0%)，距 lncRNA 上游 30.9 kb，在华南湿润区高频 (E072 92.3%, E073 88.1%)，LFMM 命中 6 个降水/辐射因子。"),
    "SV000060661_A1": ("Tier1-高置信", "88 bp LINE/CR1-X1 缺失直接落入钙调磷酸二酯酶 PDE1C 内含子 (RDA z=4.05)；广布 66 组 (AF 13.6%)，与最冷季风速正相关 (r=+0.261)，PDE1C 调控血管平滑肌张力与微循环产热/散热。"),
}

# Fix any missing loci in BIO_NOTES check
assert set(df["locus"]) == set(BIO_NOTES.keys()), f"Missing keys: {set(df['locus']) - set(BIO_NOTES.keys())}"
df["qc_tier"] = df["locus"].map(lambda x: BIO_NOTES[x][0])
df["bio_interpretation"] = df["locus"].map(lambda x: BIO_NOTES[x][1])

# Order by best_env_r then z descending
env_order = ["elev", "bio18", "bio19", "bio7", "vapr_driest", "srad_wettest", "wind_coldest"]
df["env_rank"] = df["best_env_r"].map({e: i for i, e in enumerate(env_order)})
df = df.sort_values(["env_rank", "z"], ascending=[True, False]).reset_index(drop=True)
df["rank_no"] = np.arange(1, len(df) + 1)

# Save enriched master TSV
df.to_csv(OUT / "tev29_full_annotated_table.tsv", sep="\t", index=False)

# ==============================================================================
# CHART 1: 3-panel Overview of the 29 TEVs
# ==============================================================================
fig, axes = plt.subplots(1, 3, figsize=(13.0, 4.3), gridspec_kw={"width_ratios": [1.15, 1.15, 1.15]})

# Panel A: Superfamily x SV Type stacked bar
sf_order = df["dominant_superfamily"].value_counts().index.tolist()
ins_cnt = [int(((df["dominant_superfamily"] == s) & (df["sv_type"] == "insertion")).sum()) for s in sf_order]
del_cnt = [int(((df["dominant_superfamily"] == s) & (df["sv_type"] == "deletion")).sum()) for s in sf_order]
y_pos = np.arange(len(sf_order))
axes[0].barh(y_pos, ins_cnt, color="#2E5E8E", height=0.65, label="插入 (INS, n=16)")
axes[0].barh(y_pos, del_cnt, left=ins_cnt, color="#E45756", height=0.65, label="缺失 (DEL, n=13)")
axes[0].set_yticks(y_pos)
axes[0].set_yticklabels(sf_order, fontsize=8.5)
axes[0].invert_yaxis()
axes[0].set_xlabel("TEV 数量（个）", fontsize=9, fontweight="bold")
axes[0].set_title("A. TE 超家族与 SV 类型构成", fontsize=10, fontweight="bold", pad=7)
for i, (a, b) in enumerate(zip(ins_cnt, del_cnt)):
    axes[0].text(a + b + 0.25, i, f"{a+b}", va="center", fontsize=8.5, fontweight="bold", color="#222222")
axes[0].set_xlim(0, max(a+b for a,b in zip(ins_cnt, del_cnt)) + 2.5)
axes[0].spines["top"].set_visible(False); axes[0].spines["right"].set_visible(False)
axes[0].legend(loc="lower right", fontsize=8, frameon=True, facecolor="white")

# Panel B: Length distribution (log10 bp) by TE class
cls_colors = {"LTR": "#D97706", "LINE": "#2E5E8E", "DNA": "#15803D"}
cls_list = ["LTR", "LINE", "DNA"]
for idx_c, cls in enumerate(cls_list):
    sub = df[df["dominant_class"] == cls]
    lens = np.log10(sub["sv_len_bp"].to_numpy())
    jitter = np.random.default_rng(42 + idx_c).uniform(-0.18, 0.18, len(lens))
    axes[1].scatter(np.full(len(lens), idx_c) + jitter, lens, s=55, color=cls_colors[cls],
                    alpha=0.85, edgecolors="white", linewidths=0.6)
    axes[1].hlines(np.median(lens), idx_c - 0.28, idx_c + 0.28, color="#111111", lw=2.0)
axes[1].set_xticks([0, 1, 2])
axes[1].set_xticklabels(["LTR\n(n=11, 全INS)", "LINE/CR1\n(n=13)", "DNA\n(n=5)"], fontsize=8.5)
axes[1].set_yticks([2, 3, 4])
axes[1].set_yticklabels(["100 bp", "1 kb", "10 kb"], fontsize=8.5)
axes[1].axhline(np.log10(7530), color="#B91C1C", ls="--", lw=0.9, alpha=0.7)
axes[1].text(2.38, np.log10(7530) + 0.05, "7.5 kb 完整ERV", fontsize=7.5, color="#B91C1C", ha="right")
axes[1].set_ylabel("TEV 长度 (log10 标度)", fontsize=9, fontweight="bold")
axes[1].set_title("B. 长度呈双峰分布（短片段 vs 全长ERV）", fontsize=10, fontweight="bold", pad=7)
axes[1].grid(axis="y", ls="--", alpha=0.3)
axes[1].spines["top"].set_visible(False); axes[1].spines["right"].set_visible(False)

# Panel C: Dominant climate factor x Genomic context
env_cn = {"elev": "海拔\nelev", "bio18": "热季雨\nbio18", "bio19": "冷季雨\nbio19", "vapr_driest": "干季汽压\nvapr_d",
          "srad_wettest": "湿季辐射\nsrad_w", "bio7": "年温差\nbio7", "wind_coldest": "冷季风\nwind_c"}
e_keys = [e for e in env_order if (df["best_env_r"] == e).any()]
def parse_dist(s):
    s = str(s)
    if "基因内" in s:
        return 0
    s = s.replace(" bp", "").replace(",", "").strip()
    return int(s) if s.isdigit() else 999999999

dist_vals = df["nearest_dist"].map(parse_dist)
in_gene = [int(((df["best_env_r"] == e) & (dist_vals == 0)).sum()) for e in e_keys]
near_35k = [int(((df["best_env_r"] == e) & (dist_vals > 0) & (dist_vals <= 35000)).sum()) for e in e_keys]
far_g = [int((df["best_env_r"] == e).sum()) - in_gene[i] - near_35k[i] for i, e in enumerate(e_keys)]

x_e = np.arange(len(e_keys))
axes[2].bar(x_e, in_gene, color="#1B365D", width=0.62, label="基因内 (14)")
axes[2].bar(x_e, near_35k, bottom=in_gene, color="#5B9BD5", width=0.62, label="近端 ≤35kb (12)")
axes[2].bar(x_e, far_g, bottom=np.array(in_gene)+np.array(near_35k), color="#CBD5E1", width=0.62, label="远端 >35kb (3)")
axes[2].set_xticks(x_e)
axes[2].set_xticklabels([env_cn[e] for e in e_keys], fontsize=7.6)
axes[2].set_ylabel("TEV 数量（个）", fontsize=9, fontweight="bold")
axes[2].set_title("C. 主导气候因子与基因位置分布", fontsize=10, fontweight="bold", pad=7)
axes[2].spines["top"].set_visible(False); axes[2].spines["right"].set_visible(False)
axes[2].legend(loc="upper right", fontsize=7.6, frameon=True, facecolor="white")

plt.tight_layout()
fig.savefig(CHARTS / "chart1_tev29_overview.png", dpi=300, bbox_inches="tight")
plt.close(fig)

# ==============================================================================
# CHART 2: Signed Climate Correlation Heatmap of All 29 TEVs
# ==============================================================================
corr_cols = ["r_elev", "r_bio1", "r_bio7", "r_bio18", "r_bio19", "r_vapr_driest", "r_srad_wettest", "r_wind_coldest", "r_lat"]
corr_labels = ["海拔\nelev", "年均温\nbio1", "年温差\nbio7", "热季雨\nbio18", "冷季雨\nbio19", "干季汽压\nvapr_d", "湿季辐射\nsrad_w", "冷季风\nwind_c", "纬度\nlat"]

mat = df[corr_cols].to_numpy(dtype=float)
row_labels = []
for _, r in df.iterrows():
    g = r["gene_context"].split("[")[0].split("(")[0].strip()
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
    ln = f"{r['sv_len_bp']/1000:.1f}kb" if r["sv_len_bp"] >= 1000 else f"{r['sv_len_bp']}bp"
    sv_tag = "I" if r["sv_type"] == "insertion" else "D"
    row_labels.append(f"{r['locus']} | {g} ({r['dominant_superfamily']}, {sv_tag} {ln})")

fig, ax = plt.subplots(figsize=(11.2, 8.8))
im = ax.imshow(mat, cmap="RdBu_r", vmin=-0.38, vmax=0.38, aspect="auto")
ax.set_yticks(np.arange(len(row_labels)))
ax.set_yticklabels(row_labels, fontsize=7.6)
ax.set_xticks(np.arange(len(corr_labels)))
ax.set_xticklabels(corr_labels, fontsize=8.5, fontweight="bold")
ax.xaxis.tick_top()

for i in range(mat.shape[0]):
    for j in range(mat.shape[1]):
        val = mat[i, j]
        if abs(val) >= 0.20:
            ax.text(j, i, f"{val:+.2f}", ha="center", va="center", fontsize=6.6,
                    color="white" if abs(val) >= 0.26 else "#111111", fontweight="bold")

# Subtle horizontal dividers between env groups
prev_env = df["best_env_r"].iloc[0]
for i in range(1, len(df)):
    if df["best_env_r"].iloc[i] != prev_env:
        ax.axhline(i - 0.5, color="#333333", lw=1.0, ls="--", alpha=0.6)
        prev_env = df["best_env_r"].iloc[i]

cbar = plt.colorbar(im, ax=ax, fraction=0.025, pad=0.02)
cbar.set_label("等位基因剂量与气候因子的 Pearson 相关系数 r（1,505 个体）", fontsize=8.5)
ax.set_title("29 个高置信气候适应 TEV 的多环境响应谱（粗体标注 |r| ≥ 0.20）", fontsize=11, fontweight="bold", pad=26)
plt.tight_layout()
fig.savefig(CHARTS / "chart2_tev29_climate_heatmap.png", dpi=300, bbox_inches="tight")
plt.close(fig)

# ==============================================================================
# DELIVERABLE 1: EXCEL WORKBOOK (.xlsx)
# ==============================================================================
xlsx_path = OUT / "TEV29_气候适应转座子结构变异明细表_20261209.xlsx"
wb = openpyxl.Workbook()

# Styling helpers
font_header = Font(name="Microsoft YaHei", size=10, bold=True, color="FFFFFF")
font_body = Font(name="Microsoft YaHei", size=9.5, color="1E293B")
font_bold = Font(name="Microsoft YaHei", size=9.5, bold=True, color="1B365D")
fill_navy = PatternFill("solid", fgColor="1B365D")
fill_steel = PatternFill("solid", fgColor="2E5E8E")
fill_alt = PatternFill("solid", fgColor="F8FAFC")
fill_star = PatternFill("solid", fgColor="EBF5FB")
fill_warn = PatternFill("solid", fgColor="FEF3C7")
thin_border = Border(
    left=Side(style="thin", color="CBD5E1"),
    right=Side(style="thin", color="CBD5E1"),
    top=Side(style="thin", color="CBD5E1"),
    bottom=Side(style="thin", color="CBD5E1"),
)

def style_sheet(ws, col_widths, freeze="A2", wrap_cols=None):
    wrap_cols = set(wrap_cols or [])
    ws.freeze_panes = freeze
    for col_idx, w in enumerate(col_widths, start=1):
        ws.column_dimensions[get_column_letter(col_idx)].width = w
    for row in ws.iter_rows(min_row=1, max_row=ws.max_row, min_col=1, max_col=len(col_widths)):
        for cell in row:
            cell.border = thin_border
            if cell.row == 1:
                cell.font = font_header
                cell.fill = fill_navy
                cell.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)
            else:
                cell.font = font_body
                cell.alignment = Alignment(
                    horizontal="left" if cell.column in wrap_cols else "center",
                    vertical="center",
                    wrap_text=(cell.column in wrap_cols),
                )
                if cell.row % 2 == 0:
                    cell.fill = fill_alt
    ws.row_dimensions[1].height = 28

# Sheet 1: Executive Summary
ws1 = wb.active
ws1.title = "01_总览与质控摘要"
ws1.append(["核心指标", "数值 / 详情", "专业说明"])
s1_rows = [
    ["分析来源", "1,505 个体 × 66,082 合格 SV（GRCg7b）", "固定面板 final_panel_imputed_v1，经与 R vegan::rda 10^-14 精度验证"],
    ["交集定义", "个体层偏 RDA (590) ∩ LFMM2_GC (871) ∩ TEV (190)", "按 Yuan et al. (2026) 严格标准：显著轴 |z|≥3 SD 且 |r|>0.2，TE覆盖度 >50%"],
    ["跨方法富集强度", "29 个 TEV（随机期望 1.70，17.1 倍富集）", "Fisher 单侧检验 P = 7.14 × 10^-27（放宽 r>0.2 则达 87/190 = 45.8%）"],
    ["SV 类型分布", "插入 (INS) 16 个 / 缺失 (DEL) 13 个", "11 个 LTR 逆转录病毒全部为插入（其中 8 个为 3.0–7.5 kb 近全长 ERV 插入）"],
    ["TE 超家族构成", "LINE/CR1 (13) · LTR/ERV3 (6) · LTR/ERV2 (5) · DNA (5)", "DNA 含 TcMar (2)、PIF-Harbinger (1)、Mutator (1)、hAT-Charlie (1)"],
    ["长度分布 (bp)", "最小 53 · 中位数 660 · 均值 2,625 · 最大 22,846", "呈明显双峰：短片段 CR1/DNA (53–228 bp) 与完整 ERV 前病毒 (3.0–7.5 kb)"],
    ["基因位置分布", "基因内 14 个 (48.3%) · 近端 ≤35kb 12 个 · 远端 3 个", "基因内含 2 个直接落入 UTR/外显子 (PTS、lncRNA) 与 12 个内含子"],
    ["质控分级汇总", "Tier1 明星/高置信 18 个 · Tier2 良好 8 个 · QC 警示 3 个", "3 个 QC 警示位点（全杂合/仅2组/极低频）已在明细表标黄提示，投稿前须长读长复核"],
    ["最突出生态集群", "青藏高原高海拔集群 (9 个 elev TEV)", "其中 7 个集中峰值于 3,722–4,954 m 西藏藏鸡（含 PARK2、ARID2、KHDRBS2、PLEKHB2）"],
    ["核心明星位点", "SOX5、PTS/BCO2、PARK2、CHORDC1、TMEM164/ACSL4、ELOVL4、INPP5D/ATG16L2", "完整 RSV/ERV 前病毒插入占比高，强烈建议叠加 All_molQTL_mapping / ExQTL_mapping 验证"],
]
for r in s1_rows:
    ws1.append(r)
style_sheet(ws1, [24, 48, 72], wrap_cols={2, 3})
for r_i in range(2, ws1.max_row + 1):
    ws1.cell(r_i, 1).font = font_bold
    ws1.row_dimensions[r_i].height = 24

# Sheet 2: Full 29 TEV Master Table
ws2 = wb.create_sheet("02_29个TEV全量明细")
h2 = [
    "序号", "SV位点", "质控分级", "染色体", "起始位置(GRCg7b)", "SV类型", "变异长度(bp)", "TE匹配长度(bp)", "TE覆盖度(%)",
    "TE大类", "TE超家族", "主导TE名称", "全群AF(%)", "携带个体数", "纯合个体数", "出现组数(/84)", "高频组数(≥10%)",
    "RDA主导环境", "RDA_z得分", "主导环境r(带符号)", "r_海拔", "r_年均温", "r_热季雨", "r_冷季雨", "r_干季汽压", "r_纬度",
    "所在或最近基因", "距基因距离", "50kb内其他邻近基因", "高频代表群体(频率,经纬度,海拔)", "LFMM显著环境列表", "专业生物学解析"
]
ws2.append(h2)
for _, r in df.iterrows():
    ws2.append([
        int(r["rank_no"]), r["locus"], r["qc_tier"], f"chr{r['chrom']}", int(r["pos"]), r["sv_type"],
        int(r["sv_len_bp"]), int(r["te_bp"]), float(r["te_cov_pct"]),
        r["dominant_class"], r["dominant_superfamily"], r["dominant_name"],
        float(r["AF_pct"]), int(r["carriers"]), int(r["hom_alt"]), int(r["groups_present"]), int(r["groups_ge10pct"]),
        r["best_env_r"], float(r["z"]), float(r["signed_r_best_env"]),
        float(r["r_elev"]), float(r["r_bio1"]), float(r["r_bio18"]), float(r["r_bio19"]), float(r["r_vapr_driest"]), float(r["r_lat"]),
        r["gene_context"], r["nearest_dist"], r["other_within_50kb"], r["top3_groups"],
        str(r["lfmm_envs"]).replace(";", ", "), r["bio_interpretation"],
    ])
w2 = [6, 17, 16, 8, 15, 10, 12, 13, 12, 8, 17, 16, 10, 10, 10, 12, 13, 13, 10, 14, 9, 9, 9, 9, 10, 9, 28, 14, 34, 42, 30, 58]
style_sheet(ws2, w2, freeze="D2", wrap_cols={27, 29, 30, 31, 32})
for r_i in range(2, ws2.max_row + 1):
    tier = str(ws2.cell(r_i, 3).value)
    if "QC警示" in tier:
        for c_i in range(1, len(h2) + 1):
            ws2.cell(r_i, c_i).fill = fill_warn
    elif "明星候选" in tier:
        ws2.cell(r_i, 3).fill = fill_star
        ws2.cell(r_i, 3).font = font_bold
    ws2.cell(r_i, 5).number_format = "#,##0"
    ws2.cell(r_i, 7).number_format = "#,##0"
    ws2.cell(r_i, 8).number_format = "#,##0"
    ws2.row_dimensions[r_i].height = 42

# Sheet 3: Stats Summary
ws3 = wb.create_sheet("03_分类与环境统计")
ws3.append(["统计维度", "类别", "TEV数量", "占比(%)", "INS数", "DEL数", "中位长度(bp)", "最大长度(bp)", "代表位点/基因"])
for sf, grp in df.groupby("dominant_superfamily"):
    rep = "; ".join(f"{x['locus']}({x['gene_context'].split('[')[0].split('(')[0].strip()})" for _, x in grp.head(3).iterrows())
    ws3.append([
        "TE超家族", sf, len(grp), round(len(grp)/len(df)*100, 1),
        int((grp["sv_type"]=="insertion").sum()), int((grp["sv_type"]=="deletion").sum()),
        int(grp["sv_len_bp"].median()), int(grp["sv_len_bp"].max()), rep
    ])
for env_k in env_order:
    grp = df[df["best_env_r"] == env_k]
    if len(grp) == 0: continue
    rep = "; ".join(f"{x['locus']}({x['gene_context'].split('[')[0].split('(')[0].strip()})" for _, x in grp.head(3).iterrows())
    ws3.append([
        "RDA主导环境", env_k, len(grp), round(len(grp)/len(df)*100, 1),
        int((grp["sv_type"]=="insertion").sum()), int((grp["sv_type"]=="deletion").sum()),
        int(grp["sv_len_bp"].median()), int(grp["sv_len_bp"].max()), rep
    ])
style_sheet(ws3, [16, 20, 10, 10, 9, 9, 13, 13, 56], wrap_cols={9})

# Sheet 4: RSV Special Sheet (all 8 RSV_INT loci in TEV_190)
rsv_master_path = BASE / "rsv_all_in_tev190.tsv"
ws4 = wb.create_sheet("04_RSV全长逆转录病毒专题")
ws4.append(["SV位点", "是否在29核心集", "位置(GRCg7b)", "类型/长度", "全群AF(%)", "携带/纯合/组数", "RDA_z / 主导环境", "所在或最近基因", "核心生物学解读"])
rsv_rows = [
    ["SV000026536_A1", "是 (29核心)", "chr1:65,991,669", "INS 7,531 bp (全长)", 7.35, "161 / 60 / 24组", "4.50 / bio18 (r=-0.35)", "SOX5 [内含子]", "完整 ALV-E/RSV 前病毒插入豆冠与耐寒/散热明星基因 SOX5；西藏近 5,000 m 藏鸡达 44%–60%。"],
    ["SV000070261_A1", "是 (29核心)", "chr4:13,705,116", "INS 7,530 bp (全长)", 8.52, "227 / 29 / 48组", "3.26 / bio18 (r=+0.27)", "TMEM164 [内含子]; ACSL4 (14.7kb); NXT2 (58.8kb)", "完整 ALV-E 前病毒插入，呈典型华南湿热渐变梯度（贵州/广西/广东 45%–55%，r_bio1=+0.28）。"],
    ["SV000037322_A1", "是 (29核心)", "chr9:11,540,659", "INS 5,405 bp (截短)", 2.16, "44 / 21 / 10组", "4.80 / bio19 (r=+0.21)", "ENSGALG00010018616 (上游 1.8kb)", "29 TEV 中 RDA z 最高，赣南/湘南冬雨区 85%–95%；距上游 7.5kb 参考 RSV 仅 9.3 kb，需核查单倍型。"],
    ["SV000035225_A1", "否 (TEV_190)", "chr1:187,753,417", "DEL 7,530 bp (参考携带)", 91.33, "1471 / 1278 / 84组", "4.20 / bio19", "TYR [内含子]", "【教科书级阳性对照】白羽肉鸡参考基因组隐性白羽 (recessive white) 7.5 kb ALV-E 致病插入位点！"],
    ["SV000065263_A1", "否 (TEV_190)", "chr2:125,979,780", "INS 3,615 bp (截短)", 1.83, "44 / 11 / 8组", "4.09 / elev (r=+0.18)", "CCNE2 (1.8kb); TP53INP1 (4.9kb); NDUFAF6 (32kb)", "青藏高原/横断山高海拔特异插入 (E050 44%, 西藏 18%–29%)，紧邻氧化应激/线粒体自噬基因 TP53INP1。"],
    ["SV000075859_A1", "否 (TEV_190)", "chr18:2,860,162", "INS 5,163 bp (截短)", 7.91, "180 / 58 / 27组", "2.79 / bio7", "CDRT1 (1.8kb); ARHGAP44 (2.6kb)", "云南高原 (1,400–2,000 m) 极度富集 (65%–75%)，落入双基因近端启动子区。"],
    ["SV000058757_A1", "否 (过GLS_41)", "chr2:10,948,763", "INS 7,530 bp (全长)", 0.53, "16 / 0纯合 / 13组", "3.40 / wind_coldest", "基因稀疏区 (最近 lncRNA 106.7kb)", "极近期新生完整前病毒插入，16 携带者全为杂合 (0 纯合)，同时通过 group_spatial_GLS BH≤0.05。"],
    ["SV000037321_A1", "否 (TEV_190)", "chr9:11,531,377", "DEL 7,530 bp (参考携带)", 75.12, "1398 / 863 / 84组", "2.43 / bio19 (r=-0.26)", "ENSGALG00010018616 [外显子/UTR]; ZIC4 (45kb)", "参考基因组携带的 7.5 kb RSV，与 SV000037322_A1 相距仅 9.3 kb 且对 bio19 方向相反。"],
]
for rr in rsv_rows:
    ws4.append(rr)
style_sheet(ws4, [18, 15, 19, 22, 11, 18, 22, 34, 62], wrap_cols={8, 9})
for r_i in range(2, ws4.max_row + 1):
    ws4.row_dimensions[r_i].height = 36

# Sheet 5: Methods & Dictionary
ws5 = wb.create_sheet("05_方法与字段说明")
ws5.append(["项目 / 字段", "定义与计算口径"])
m_rows = [
    ["参考基因组与注释", "Gallus_gallus.bGalGal1.mat.broiler.GRCg7b (Ensembl release 115 GTF)；TE 注释来源：population_877_site_metrics.tsv.gz (TE_coverage > 50%)"],
    ["个体层偏 RDA (Job 256277)", "1,505 个体 × 66,082 合格 SV (残留 2.87% 缺失均值填补)；7 个严格 VIF<5 & |r|<0.7 气候因子 (bio7, vapr_driest, bio19, elev, srad_wettest, wind_coldest, bio18)；Condition(PC1–PC5)；与 R vegan::rda 对拍误差 <10^-13。"],
    ["偏 RDA 显著性与候选标准", "全局 F=3.4704，个体 500 次置换 P=0.0020（7 轴全 P=0.0020）、84 组整组置换 P=0.0020、34 区块整组置换 P=0.0060。按 Yuan et al. (2026) 标准取显著轴 |z|≥3 SD 且 |r|>0.2 得 590 个 RDA 候选。"],
    ["LFMM2_GC 与 TEV 交集", "LFMM2_derived_GC (PC5/K10，分环境 BH q<0.05) 得 871 唯一 SV，精确比对确认 190 个 TEV；与 590 个 RDA 候选交集得 29 个 TEV（17.1 倍富集，Fisher P=7.14e-27）。"],
    ["质控分级标准", "Tier1-明星候选/高置信：生物学机制明确、多群体广布且纯合/杂合比例健康；Tier2-良好：统计显著但位于基因间区或近邻仅 lncRNA；QC警示：仅极少数群体出现、极低频或 100% 杂合（疑似重复区假杂合），发表前须 IGV/长读长核查。"],
]
for mr in m_rows:
    ws5.append(mr)
style_sheet(ws5, [28, 105], wrap_cols={2})
for r_i in range(2, ws5.max_row + 1):
    ws5.cell(r_i, 1).font = font_bold
    ws5.row_dimensions[r_i].height = 30

wb.save(xlsx_path)
print("Saved Excel:", xlsx_path)

# ==============================================================================
# DELIVERABLE 2: MARKDOWN REPORT (.md)
# ==============================================================================
md_path = OUT / "TEV29_气候适应转座子结构变异详细专业解析报告_20261209.md"
md_lines = [
    "# 家鸡 29 个高置信气候适应转座子结构变异（TEV）详细专业解析报告",
    "",
    "> **生成日期**：2026-12-09 · **参考基因组**：GRCg7b (Ensembl release 115) · **样本面板**：1,505 个体 / 84 环境组 / 34 空间区块 / 66,082 合格 SV",
    "> **筛选口径**：个体层全基因组偏 RDA（7 个严格 `VIF<5` & `|r|<0.7` 气候因子 + `Condition(PC1–PC5)`，显著轴 `|z|≥3 SD` 且 `|r|>0.2`，共 590 候选）∩ `LFMM2_derived_GC`（分环境 BH `q<0.05`，871 候选）∩ 精确核对 `TEV`（`TE_coverage > 50%`，190 个）= **29 个高置信 TEV**（随机期望 1.70，**17.1 倍显著富集，Fisher 单侧 `P = 7.14 × 10⁻²⁷`**）。",
    "",
    "---",
    "",
    "## 一、总体特征与核心发现摘要",
    "",
    "1. **SV 类型与 TE 分类构成**：",
    "   - **SV 类型**：插入（`INS`）**16 个**、缺失（`DEL`）**13 个**。",
    "   - **`LINE/CR1`**：**13 个（44.8%）**，多为 53–1,359 bp 片段（另含 1 个 22,846 bp 需复核的大缺失）。",
    "   - **`LTR`（内源性逆转录病毒 ERV）**：**11 个（37.9%）**——**全部为插入（INS）**，含 `LTR/ERV3`（6 个）与 `LTR/ERV2`（5 个），其中 **8 个为 3.0–7.5 kb 的近全长前病毒插入**（`TE_coverage` 98.7%–99.9%），携带极强顺式调控潜力的 LTR 启动子/增强子。",
    "   - **`DNA` 转座子**：**5 个（17.2%）**，含 `DNA/TcMar`（2）、`DNA/PIF-Harbinger`（1）、`DNA/Mutator`（1）、`DNA/hAT-Charlie`（1），长度 95–767 bp。",
    "2. **长度分布（双峰格局）**：范围 **53 bp – 22,846 bp**，中位数 **660 bp**，均值 **2,625 bp**，清晰分化为“短片段 CR1/DNA（53–228 bp）”与“完整 ERV 前病毒插入（3,047–7,531 bp）”。",
    "3. **基因功能区富集**：**14 / 29（48.3%）直接落入基因内部**（2 个位于外显子/UTR，12 个位于内含子），另有 **12 个位于基因 ±35 kb 近端调控区**，仅 3 个距离超过 50 kb。",
    "4. **三大生态–分子主线**：",
    "   - **青藏高原高海拔适应集群（9 个 `elev` TEV）**：其中 7 个精准峰值于海拔 **3,722–4,954 m 西藏藏鸡**（`E016/E017/E019/E022`），命中线粒体自噬核心基因 **`PARK2`**（4.2 kb `EAVHP_INT` 插入）、染色质重塑 **`ARID2`**、`KHDRBS2`（6.3 kb `Kronos_INT` 插入）、`CD99` 邻近 lncRNA（6.3 kb `Kronos_INT` 插入）及 `PLEKHB2`。",
    "   - **热湿/冷热适应与膜脂/蛋白稳态集群（`bio18` / `bio7`）**：命中鸡冠散热经典基因 **`SOX5`**（7.5 kb 完整 `RSV_INT` 插入，高海拔藏鸡 44%–60% 高频）、长链脂肪酸代谢 **`ELOVL4`** 与 **`TMEM164 / ACSL4 / NXT2`**（7.5 kb 完整 `RSV_INT` 插入，华南湿热区 45%–55% 高频）、HSP90 伴侣 **`CHORDC1`**（6.2 kb `GGERVK1-int` 插入，关联年温差 `bio7`）。",
    "   - **氧化应激、类胡萝卜素与免疫稳态集群（`bio19` / `vapr_driest` / `wind_coldest`）**：命中 **`PTS` 外显子 / `BCO2` 下游 0.5 kb**（201 bp `CR1L` 缺失）、免疫磷酸酶 **`INPP5D` / `ATG16L2`**、血管微循环 **`PDE1C`** 与蛋白酶体 **`PSMC3`**。",
    "5. **数据驱动质控分级**：**Tier1 明星/高置信 18 个**、**Tier2 良好 8 个**、**QC 警示 3 个**（`SV000019624_A1` 仅 2 组出现、`SV000022939_A1` 1,490 携带者 100% 杂合、`SV000010743_A1` 极低频 0.33%，投稿前须排除或长读长核查）。",
    "",
    "![29个TEV总体特征](charts/chart1_tev29_overview.png)",
    "",
    "---",
    "",
    "## 二、全部 29 个高置信 TEV 完整明细表",
    "",
    "| # | SV 位点 | 质控分级 | 位置 (GRCg7b) | 类型/长度 | TE 亚家族 (元件名 / 覆盖度) | 全群 AF (携带/纯合/组) | 主导环境 (z / r) | 所在或最近基因（50 kb 邻近） |",
    "|---:|---|---|---|---|---|---|---|",
]

for _, r in df.iterrows():
    ln_s = f"{int(r['sv_len_bp']):,} bp"
    sv_s = "INS" if r["sv_type"] == "insertion" else "DEL"
    g_extra = f"；{r['other_within_50kb']}" if str(r["other_within_50kb"]) != "-" else ""
    gene_s = f"{r['gene_context']}{g_extra}"
    if len(gene_s) > 75:
        gene_s = gene_s[:74] + "…"
    md_lines.append(
        f"| {int(r['rank_no'])} | `{r['locus']}` | {r['qc_tier']} | `chr{r['chrom']}:{int(r['pos']):,}` | {sv_s} {ln_s} | "
        f"`{r['dominant_superfamily']}` (`{r['dominant_name']}`, {r['te_cov_pct']:.1f}%) | "
        f"{r['AF_pct']:.2f}% ({int(r['carriers'])}/{int(r['hom_alt'])}/{int(r['groups_present'])}组) | "
        f"`{r['best_env_r']}` ({r['z']:.2f} / {r['signed_r_best_env']:+.2f}) | {gene_s} |"
    )

md_lines += [
    "",
    "![29个TEV多环境响应热图](charts/chart2_tev29_climate_heatmap.png)",
    "",
    "---",
    "",
    "## 三、逐条专业生物学解析（按主导气候因子分组）",
    "",
]

env_titles = {
    "elev": "3.1 海拔（`elev`）主导集群（9 个 TEV —— 显著聚焦青藏高原藏鸡）",
    "bio18": "3.2 最热季降水（`bio18`）主导集群（7 个 TEV —— 散热、膜脂代谢与全长 ERV 插入）",
    "bio19": "3.3 最冷季降水（`bio19`）主导集群（6 个 TEV —— `PTS/BCO2` 与赣湘冬雨 RSV）",
    "bio7": "3.4 年温差（`bio7`）主导位点（1 个 TEV —— `CHORDC1` 热休克伴侣）",
    "vapr_driest": "3.5 最干季水汽压（`vapr_driest`）主导集群（3 个 TEV —— 免疫自噬与干旱适应）",
    "srad_wettest": "3.6 最湿季太阳辐射（`srad_wettest`）主导集群（2 个 TEV —— 蛋白稳态与信号通路）",
    "wind_coldest": "3.7 最冷季风速（`wind_coldest`）主导位点（1 个 TEV —— `PDE1C` 血管微循环）",
}

for ek in env_order:
    sub = df[df["best_env_r"] == ek]
    if len(sub) == 0: continue
    md_lines.append(f"### {env_titles[ek]}")
    md_lines.append("")
    for _, r in sub.iterrows():
        sv_cn = "插入 (INS)" if r["sv_type"] == "insertion" else "缺失 (DEL)"
        md_lines.append(
            f"- **#{int(r['rank_no'])} `{r['locus']}`【{r['qc_tier']}】** — `chr{r['chrom']}:{int(r['pos']):,}` | {sv_cn} **{int(r['sv_len_bp']):,} bp** | "
            f"`{r['dominant_superfamily']}` / `{r['dominant_name']}`（TE 覆盖 {r['te_cov_pct']:.1f}%）| "
            f"AF = **{r['AF_pct']:.2f}%**（{int(r['carriers'])} 携带 / {int(r['hom_alt'])} 纯合 / {int(r['groups_present'])} 组）| "
            f"RDA `z = {r['z']:.2f}`，`r({r['best_env_r']}) = {r['signed_r_best_env']:+.3f}`"
        )
        md_lines.append(f"  - **基因位置**：{r['gene_context']}；50 kb 邻近：{r['other_within_50kb']}")
        md_lines.append(f"  - **高频代表群体**：{r['top3_groups']}")
        md_lines.append(f"  - **专业解析**：{r['bio_interpretation']}")
    md_lines.append("")

md_lines += [
    "---",
    "",
    "## 四、专题深挖：`RSV_INT`（ALV-E 内源性逆转录病毒）完整插入全景与阳性对照验证",
    "",
    "在 `TEV_190` 候选中共有 **8 个 `RSV_INT`（`LTR/ERV2`，即鸟类 α-逆转录病毒 ALV-E / `ev` 位点）相关 SV**，其中 **3 个进入上述 29 核心集**，另含 1 个教科书级阳性对照和 2 个极具区域适应价值的截短插入：",
    "",
    "| SV 位点 | 归属 | 位置 (GRCg7b) | 类型与长度 | 全群 AF | 基因位置 | 核心生物学意义 |",
    "|---|---|---|---|---:|---|---|",
]
for rr in rsv_rows:
    md_lines.append(f"| `{rr[0]}` | {rr[1]} | `{rr[2]}` | {rr[3]} | {rr[4]}% | {rr[7]} | {rr[8]} |")

md_lines += [
    "",
    "> **核心启示**：",
    "> 1. **`TYR` 内含子 7,530 bp `RSV_INT`（`SV000035225_A1`）** 精准复现了白羽肉鸡著名的隐性白羽（recessive white）致病 ALV-E 插入（Chang et al., 2006, *JBC*），从功能遗传学层面直接验证了泛基因组 SV 分型与 TE 注释链条的高可靠性。",
    "> 2. **7.5 kb 完整前病毒插入（`SOX5`、`TMEM164/ACSL4`）** 在鸡基因组中代表极其年轻的逆转录病毒整合事件，其两端 LTR 携带天然强顺式启动子/增强子，建议下一步优先在 `master` 的 `All_molQTL_mapping` / `ExQTL_mapping` 中检索表达/剪接调控（eQTL/sQTL）证据。",
    "",
    "---",
    "",
    "## 五、数据与文件位置索引",
    "",
    "- **本报告输出目录**：`docs/tev_parallel_adaptation/`（或 `--out-dir` 指定路径）",
    "- **复现脚本目录**：`tev_parallel_adaptation/plotting_py/build_tev29_charts_excel_md.py`",
    "- **包含文件**：",
    "  1. `TEV29_气候适应转座子结构变异详细专业解析报告_20261209.pdf`（排版图文完整报告）",
    "  2. `TEV29_气候适应转座子结构变异明细表_20261209.xlsx`（5 工作表结构化明细与质控表）",
    "  3. `TEV29_气候适应转座子结构变异详细专业解析报告_20261209.md`（Markdown 完整报告）",
    "  4. `tev29_full_annotated_table.tsv`（程序可读全字段制表符文件）",
]

md_path.write_text("\n".join(md_lines) + "\n", encoding="utf-8")
print("Saved Markdown:", md_path)
