import csv
from pathlib import Path
from reportlab.lib import colors
from reportlab.lib.enums import TA_CENTER, TA_LEFT
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib.units import mm
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.platypus import (
    Image,
    KeepTogether,
    PageBreak,
    Paragraph,
    SimpleDocTemplate,
    Spacer,
    Table,
    TableStyle,
)

import argparse
SCRIPT_DIR = Path(__file__).resolve().parent
MODULE_DIR = SCRIPT_DIR.parent
def _find_cjk_font(custom=None):
    cands = ([custom] if custom else []) + [
        "/usr/share/fonts/truetype/arphic/uming.ttc",
        "/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc",
        "/usr/share/fonts/noto-cjk/NotoSansCJK-Regular.ttc",
        "/System/Library/Fonts/PingFang.ttc",
    ]
    for fp in cands:
        if fp and Path(fp).exists():
            return str(fp)
    raise FileNotFoundError("No CJK TrueType font found. Pass --font-path /path/to/cjk_font.ttc")

_ap = argparse.ArgumentParser(description="Build TEV29 detailed Chinese analysis PDF report.")
_ap.add_argument("--data-dir", type=Path, default=MODULE_DIR / "example_data")
_ap.add_argument("--charts-dir", type=Path, default=MODULE_DIR / "output_py/tev29_deliverables/charts")
_ap.add_argument("--out-pdf", type=Path, default=MODULE_DIR / "output_py/TEV29_detailed_report.pdf")
_ap.add_argument("--font-path", type=str, default=None)
_args = _ap.parse_args()
BASE = _args.data_dir
OUT = _args.data_dir
CHARTS = _args.charts_dir
OUT_PDF = _args.out_pdf
OUT_PDF.parent.mkdir(parents=True, exist_ok=True)
FONT_PATH = _find_cjk_font(_args.font_path)
pdfmetrics.registerFont(TTFont("UMing", FONT_PATH, subfontIndex=0))
FONT_NAME = "UMing"

# Palette
NAVY = colors.HexColor("#1B365D")
STEEL = colors.HexColor("#2E5E8E")
LIGHT_BG = colors.HexColor("#F1F5F9")
ALT_ROW = colors.HexColor("#F8FAFC")
STAR_BG = colors.HexColor("#EBF5FB")
WARN_BG = colors.HexColor("#FFF7E6")
WARN_BORDER = colors.HexColor("#D97706")
BORDER = colors.HexColor("#CBD5E1")
TEXT = colors.HexColor("#1E293B")
MUTED = colors.HexColor("#64748B")

def mk_style(name, size=8.8, leading=13.2, color=TEXT, align=TA_LEFT, sb=0, sa=3.5):
    return ParagraphStyle(
        name, fontName=FONT_NAME, fontSize=size, leading=leading,
        textColor=color, alignment=align, spaceBefore=sb, spaceAfter=sa, wordWrap="CJK"
    )

S_TITLE = mk_style("Title", size=16.5, leading=21.5, color=colors.white, sa=3)
S_SUB = mk_style("Sub", size=8.8, leading=12.5, color=colors.HexColor("#DCE8F5"), sa=0)
S_H1 = mk_style("H1", size=11.5, leading=15.5, color=NAVY, sb=6, sa=3)
S_H2 = mk_style("H2", size=9.6, leading=13.2, color=STEEL, sb=4.5, sa=1.8)
S_BODY = mk_style("Body", size=8.6, leading=13.0, color=TEXT, sa=3.2)
S_BUL = mk_style("Bul", size=8.3, leading=12.4, color=TEXT, sa=2.4)
S_CAP = mk_style("Cap", size=7.8, leading=11.2, color=MUTED, sb=2.5, sa=5)
S_TH = mk_style("TH", size=7.4, leading=9.8, color=colors.white, align=TA_CENTER, sa=0)
S_TD = mk_style("TD", size=7.1, leading=9.8, color=TEXT, align=TA_LEFT, sa=0)
S_TD_C = mk_style("TDC", size=7.1, leading=9.8, color=TEXT, align=TA_CENTER, sa=0)
S_ITEM = mk_style("Item", size=7.65, leading=10.9, color=TEXT, sa=1.8)

def P(txt, st=S_BODY):
    return Paragraph(txt, st)

def banner():
    data = [
        [P("家鸡 29 个高置信气候适应转座子结构变异（TEV）详细专业解析报告", S_TITLE)],
        [P("个体层全基因组偏 RDA (590) ∩ LFMM2_GC (871) ∩ TEV (190) · 17.1 倍显著富集 (P = 7.14×10^-27) · GRCg7b (Ensembl 115) · 2026-12-09", S_SUB)],
    ]
    t = Table(data, colWidths=[176 * mm])
    t.setStyle(TableStyle([
        ("BACKGROUND", (0, 0), (-1, -1), NAVY),
        ("TOPPADDING", (0, 0), (-1, 0), 10),
        ("BOTTOMPADDING", (0, 0), (-1, 0), 2),
        ("TOPPADDING", (0, 1), (-1, 1), 1),
        ("BOTTOMPADDING", (0, 1), (-1, 1), 9),
        ("LEFTPADDING", (0, 0), (-1, -1), 11),
        ("RIGHTPADDING", (0, 0), (-1, -1), 11),
    ]))
    return t

def callout(title, bullets, bg=LIGHT_BG, bar=STEEL):
    body = f"<font color='{bar.hexval()}'>■ {title}</font><br/>" + "<br/>".join(bullets)
    t = Table([[P(body, S_BUL)]], colWidths=[176 * mm])
    t.setStyle(TableStyle([
        ("BACKGROUND", (0, 0), (-1, -1), bg),
        ("LINEBEFORE", (0, 0), (0, -1), 3.0, bar),
        ("TOPPADDING", (0, 0), (-1, -1), 6),
        ("BOTTOMPADDING", (0, 0), (-1, -1), 6),
        ("LEFTPADDING", (0, 0), (-1, -1), 9),
        ("RIGHTPADDING", (0, 0), (-1, -1), 9),
    ]))
    return t

def h1_bar(txt):
    t = Table([[P(txt, S_H1)]], colWidths=[176 * mm])
    t.setStyle(TableStyle([
        ("LINEBELOW", (0, 0), (-1, 0), 1.1, STEEL),
        ("TOPPADDING", (0, 0), (-1, -1), 1),
        ("BOTTOMPADDING", (0, 0), (-1, -1), 2),
        ("LEFTPADDING", (0, 0), (-1, -1), 0),
        ("RIGHTPADDING", (0, 0), (-1, -1), 0),
    ]))
    return t

def make_table(headers, rows, widths, center_cols=None, warn_rows=None, star_rows=None):
    center_cols = set(center_cols or [])
    warn_rows = set(warn_rows or [])
    star_rows = set(star_rows or [])
    data = [[P(h, S_TH) for h in headers]]
    for row in rows:
        data.append([P(str(v).replace("\n", "<br/>"), S_TD_C if i in center_cols else S_TD) for i, v in enumerate(row)])
    t = Table(data, colWidths=widths, repeatRows=1)
    st = [
        ("BACKGROUND", (0, 0), (-1, 0), NAVY),
        ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
        ("GRID", (0, 0), (-1, -1), 0.3, BORDER),
        ("TOPPADDING", (0, 0), (-1, -1), 3.2),
        ("BOTTOMPADDING", (0, 0), (-1, -1), 3.2),
        ("LEFTPADDING", (0, 0), (-1, -1), 3.8),
        ("RIGHTPADDING", (0, 0), (-1, -1), 3.8),
    ]
    for r_idx in range(1, len(data)):
        if (r_idx - 1) in warn_rows:
            st.append(("BACKGROUND", (0, r_idx), (-1, r_idx), WARN_BG))
        elif (r_idx - 1) in star_rows:
            st.append(("BACKGROUND", (0, r_idx), (-1, r_idx), STAR_BG))
        elif r_idx % 2 == 0:
            st.append(("BACKGROUND", (0, r_idx), (-1, r_idx), ALT_ROW))
    t.setStyle(TableStyle(st))
    return t

def on_page(canvas, doc):
    canvas.saveState()
    w, h = A4
    if doc.page > 1:
        canvas.setStrokeColor(BORDER)
        canvas.setLineWidth(0.45)
        canvas.line(17 * mm, h - 12 * mm, w - 17 * mm, h - 12 * mm)
        canvas.setFont(FONT_NAME, 7.3)
        canvas.setFillColor(MUTED)
        canvas.drawString(17 * mm, h - 10.2 * mm, "家鸡 29 个高置信气候适应转座子结构变异（TEV）详细专业解析报告 (2026-12-09)")
        canvas.drawRightString(w - 17 * mm, h - 10.2 * mm, "GRCg7b · Individual Partial RDA ∩ LFMM2_GC ∩ TEV")
    canvas.setStrokeColor(BORDER)
    canvas.setLineWidth(0.45)
    canvas.line(17 * mm, 12 * mm, w - 17 * mm, 12 * mm)
    canvas.setFont(FONT_NAME, 7.3)
    canvas.setFillColor(MUTED)
    canvas.drawString(17 * mm, 8.2 * mm, "样本面板：1,505 个体 / 84 环境组 / 66,082 SV · 精度校验：R vegan::rda (<10^-13)")
    canvas.drawRightString(w - 17 * mm, 8.2 * mm, f"第 {doc.page} 页")
    canvas.restoreState()

def main():
    with open(OUT / "tev29_full_annotated_table.tsv", encoding="utf-8") as f:
        rows_data = list(csv.DictReader(f, delimiter="\t"))

    doc = SimpleDocTemplate(
        str(OUT_PDF), pagesize=A4,
        leftMargin=17 * mm, rightMargin=17 * mm,
        topMargin=15.5 * mm, bottomMargin=15.5 * mm,
        title="家鸡 29 个高置信气候适应转座子结构变异（TEV）详细专业解析报告",
    )

    story = []
    # ==================== PAGE 1: Banner + Executive Summary + Chart 1 ====================
    story.append(banner())
    story.append(Spacer(1, 4 * mm))

    story.append(callout(
        "核心研究结论与总体统计摘要（29 个高置信 TEV）",
        [
            "1. 筛选口径与显著富集：基于 1,505 个体 × 66,082 合格 SV（7 个严格 VIF<5 & |r|<0.7 气候因子 + Condition(PC1–PC5)，全局 F=3.47, P=0.0020，7 轴全显著），按 Yuan et al. (2026) 规则（显著轴 |z|≥3 SD 且 |r|>0.2）筛出 590 个 RDA 候选，与 LFMM2_GC (871) 及 TEV (190) 交集得 29 个高置信 TEV（随机期望仅 1.70，17.1 倍富集，Fisher 单侧 P = 7.14×10^-27）。",
            "2. 类型与长度双峰结构：插入 (INS) 16 个、缺失 (DEL) 13 个；按 TE 超家族分：LINE/CR1 13 个 (44.8%)、LTR/ERV3 6 个 (20.7%)、LTR/ERV2 5 个 (17.2%)、DNA 转座子 5 个 (17.2%)。全部 11 个 LTR 均为插入，其中 8 个为 3.0–7.5 kb 近全长 ERV 前病毒插入（覆盖度 98.7%–99.9%）；长度范围 53–22,846 bp（中位 660 bp，均值 2,625 bp）。",
            "3. 基因区高度富集与三大生态主线：14/29 (48.3%) 直接落入基因内部（含 2 个外显子/UTR、12 个内含子），12/29 位于基因 ±35 kb 近端调控区。呈现三大清晰适应主线：(a) 青藏高原高海拔集群（9 个 elev TEV，7 个峰值于 3,722–4,954 m 西藏藏鸡，命中 PARK2、ARID2、KHDRBS2）；(b) 热湿/散热与膜脂蛋白稳态（SOX5、ELOVL4、TMEM164/ACSL4/NXT2、CHORDC1）；(c) 氧化应激与免疫稳态（PTS/BCO2、INPP5D/ATG16L2、PDE1C、PSMC3）。",
            "4. 质控分级提示：Tier1 明星/高置信 18 个、Tier2 良好 8 个、QC 警示 3 个（SV000019624_A1 仅 2 组出现、SV000022939_A1 1,490 例全杂合疑为重复区假杂合、SV000010743_A1 极低频 0.33%），已在下表淡黄标出。",
        ],
    ))
    story.append(Spacer(1, 3.5 * mm))

    story.append(h1_bar("一、29 个高置信 TEV 组成、长度与气候–基因格局总览"))
    story.append(Spacer(1, 2 * mm))
    story.append(Image(str(CHARTS / "chart1_tev29_overview.png"), width=176 * mm, height=58 * mm))
    story.append(P("图 1. 29 个高置信气候适应 TEV 的总体特征。(A) TE 超家族与 SV 类型构成：11 个 LTR 逆转录病毒全部为插入（INS），LINE/CR1 与 DNA 转座子以缺失/短片段插入为主。(B) 长度呈显著双峰分布：短片段 CR1/DNA (53–228 bp) 与 3.0–7.5 kb 近全长 ERV 前病毒插入。(C) 主导气候因子与基因位置分布：海拔 (elev, 9 个) 与最热季降水 (bio18, 7 个) 命中最多，近半数 (14/29) 直接位于基因内部。", S_CAP))

    # Compact summary table on Page 1 bottom
    sum_h = ["统计类别", "亚类分布与数量", "核心代表位点与明星基因"]
    sum_r = [
        ["TE 超家族", "LINE/CR1 (13) · LTR/ERV3 (6) · LTR/ERV2 (5) · DNA/TcMar (2) · Harbinger/Mutator/Charlie (各1)", "全长 ERV 插入集中于 SOX5、TMEM164/ACSL4、PARK2、CHORDC1、ELOVL4、KHDRBS2"],
        ["基因区定位", "外显子/UTR 2 个 · 内含子 12 个 · 近端 ≤35kb 12 个 · 远端 >50kb 3 个", "外显子/UTR：PTS (距 BCO2 0.5 kb) 与 chr1 lncRNA (距 CD99 26 kb)"],
        ["主导生态压力", "elev (9) · bio18 (7) · bio19 (6) · vapr_driest (3) · srad_wettest (2) · bio7 (1) · wind_coldest (1)", "海拔集群与最热季降水集群占比达 55.2% (16/29)，对应高原低氧与湿热散热主轴"],
    ]
    story.append(make_table(sum_h, sum_r, [26 * mm, 76 * mm, 74 * mm], center_cols={0}))

    story.append(PageBreak())

    # ==================== PAGE 2: Chart 2 (Climate Response Heatmap) ====================
    story.append(h1_bar("二、29 个高置信 TEV 的多环境气候响应谱（1,505 个体带符号相关热图）"))
    story.append(Spacer(1, 2 * mm))
    story.append(Image(str(CHARTS / "chart2_tev29_climate_heatmap.png"), width=176 * mm, height=138 * mm))
    story.append(P("图 2. 全部 29 个 TEV 的等位基因剂量与 8 个核心气候因子及纬度的带符号 Pearson 相关热图（1,505 个体；粗体标出 |r| ≥ 0.20）。可见清晰的模块聚类：顶部海拔集群 (elev, 9 个) 统一呈高海拔正相关、年均温负相关与干季汽压负相关（精准对应青藏高原干冷低氧）；bio18 集群内 SOX5/ELOVL4 与 TMEM164/ACSL4 呈典型南北/冷热反向选择梯度。", S_CAP))

    story.append(Spacer(1, 2 * mm))
    story.append(callout(
        "热图核心生物学解读（可直接用于论文 Results 描述）",
        [
            "• 青藏高原低氧/严寒模块（图 2 上部 9 行）：SV000036823_A1 (PLEKHB2)、SV000024709_A1 (ARID2)、SV000017235_A1 (PARK2)、SV000019495_A1 (KHDRBS2)、SV000030864_A1 (CD99 邻近) 等 7 个位点呈现高度一致的“高海拔正相关 + 年均温负相关 + 干季水汽压负相关”响应谱，高频集中于海拔 3,722–4,954 m 的西藏藏鸡群体。",
            "• 温湿热应激反向梯度模块（bio18 区块）：SOX5 内含子 7.5 kb RSV 插入 (r_bio18 = -0.35) 与 ELOVL4 上游 3.0 kb ERV3 插入 (r_bio18 = -0.22) 富集于冷凉高海拔区；相反，TMEM164/ACSL4 的 7.5 kb RSV 插入 (r_bio18 = +0.27, r_bio1 = +0.28, r_lat = -0.27) 与 KMT2C 缺失 (r_bio18 = +0.21) 强烈富集于华南低纬湿热区。",
        ],
    ))

    story.append(PageBreak())

    # ==================== PAGES 3-4: Complete 29-TEV Master Table ====================
    story.append(h1_bar("三、全部 29 个高置信 TEV 完整明细表（按主导气候因子与 RDA z 值排序）"))
    story.append(P("浅蓝底色标注 Tier1 明星候选，浅黄底色标注 QC 警示位点（发表前须长读长或群体结构复核）。", S_CAP))

    t_h = ["#", "SV 位点 / 质控", "位置 (GRCg7b)", "类型/长度", "TE 超家族 / 元件名", "AF% (携/纯/组)", "主导环境 (z / r)", "所在或最近基因（50 kb 邻近）"]
    t_r = []
    warn_idx, star_idx = [], []
    for idx_r, r in enumerate(rows_data):
        if "QC警示" in r["qc_tier"]:
            warn_idx.append(idx_r)
        elif "明星候选" in r["qc_tier"]:
            star_idx.append(idx_r)
        sv_s = "INS" if r["sv_type"] == "insertion" else "DEL"
        ln_s = f"{int(r['sv_len_bp']):,} bp"
        g_extra = "" if r["other_within_50kb"] == "-" else f"；邻:{r['other_within_50kb']}"
        g_full = r["gene_context"] + g_extra
        if len(g_full) > 58:
            g_full = g_full[:57] + "…"
        t_r.append([
            r["rank_no"],
            f"{r['locus']}\n[{r['qc_tier']}]",
            f"chr{r['chrom']}:{int(r['pos']):,}",
            f"{sv_s}\n{ln_s}",
            f"{r['dominant_superfamily']}\n{r['dominant_name']} ({float(r['te_cov_pct']):.0f}%)",
            f"{float(r['AF_pct']):.1f}%\n({r['carriers']}/{r['hom_alt']}/{r['groups_present']}组)",
            f"{r['best_env_r']}\nz={float(r['z']):.2f} / r={float(r['signed_r_best_env']):+.2f}",
            g_full,
        ])
    story.append(make_table(
        t_h, t_r,
        [7 * mm, 26 * mm, 24 * mm, 14 * mm, 28 * mm, 19 * mm, 21 * mm, 37 * mm],
        center_cols={0, 3, 5, 6}, warn_rows=warn_idx, star_rows=star_idx
    ))

    story.append(PageBreak())

    # ==================== PAGES 5-6: Item-by-Item Expert Biological Interpretation ====================
    story.append(h1_bar("四、29 个高置信 TEV 逐条专业生物学与群体遗传解析"))
    env_titles = {
        "elev": "4.1 海拔（elev）主导集群（9 个 TEV —— 显著富集于青藏高原藏鸡）",
        "bio18": "4.2 最热季降水（bio18）主导集群（7 个 TEV —— 散热、膜脂代谢与完整 ERV 插入）",
        "bio19": "4.3 最冷季降水（bio19）主导集群（6 个 TEV —— PTS/BCO2 与赣湘冬雨 RSV）",
        "bio7": "4.4 年温差（bio7）主导位点（1 个 TEV —— CHORDC1 热休克分子伴侣）",
        "vapr_driest": "4.5 最干季水汽压（vapr_driest）主导集群（3 个 TEV —— 免疫自噬与干燥适应）",
        "srad_wettest": "4.6 最湿季辐射（srad_wettest）主导集群（2 个 TEV —— 蛋白稳态与信号通路）",
        "wind_coldest": "4.7 最冷季风速（wind_coldest）主导位点（1 个 TEV —— PDE1C 血管微循环）",
    }
    env_order = ["elev", "bio18", "bio19", "bio7", "vapr_driest", "srad_wettest", "wind_coldest"]
    for ek in env_order:
        sub = [r for r in rows_data if r["best_env_r"] == ek]
        if not sub: continue
        block = [P(env_titles[ek], S_H2)]
        for r in sub:
            sv_cn = "INS" if r["sv_type"] == "insertion" else "DEL"
            line_txt = (
                f"<font color='#1B365D'>#{r['rank_no']} {r['locus']} [{r['qc_tier']}]</font> · "
                f"chr{r['chrom']}:{int(r['pos']):,} | {sv_cn} {int(r['sv_len_bp']):,} bp | "
                f"{r['dominant_superfamily']} ({r['dominant_name']}, {float(r['te_cov_pct']):.1f}%) | "
                f"AF={float(r['AF_pct']):.2f}% ({r['carriers']}携/{r['hom_alt']}纯/{r['groups_present']}组) | "
                f"RDA z={float(r['z']):.2f}, r={float(r['signed_r_best_env']):+.3f}<br/>"
                f"<font color='#475569'>基因与高频组：</font>{r['gene_context']}；高频组：{r['top3_groups']}<br/>"
                f"<font color='#2E5E8E'>解析：</font>{r['bio_interpretation']}"
            )
            block.append(P(line_txt, S_ITEM))
        story.append(KeepTogether(block[:2]))
        for item in block[2:]:
            story.append(item)

    story.append(PageBreak())

    # ==================== FINAL PAGE: RSV Deep Dive & Positive Control + Server Paths ====================
    story.append(h1_bar("五、专题深挖：全部 RSV_INT（ALV-E 内源性逆转录病毒）插入解读与阳性对照验证"))
    story.append(Spacer(1, 2 * mm))
    story.append(P("在鸡泛转座子库中，RSV_INT (LTR/ERV2) 对应鸟类 α-逆转录病毒 / 内源性禽白血病病毒（ALV-E / ev 位点），完整前病毒标准长度约为 7.5 kb，两端 LTR 携带强启动子/增强子与剪接信号。在 TEV_190 候选中共有 8 个 RSV_INT 相关位点（含 29 核心集中的 3 个插入、另 3 个插入及 2 个参考基因组携带的 7.5 kb 插入）：", S_BODY))

    rsv_h = ["SV 位点", "归属", "位置 (GRCg7b)", "类型 / 长度", "AF%", "所在或最近基因", "核心生物学与验证解读"]
    rsv_r = [
        ["SV000026536_A1", "29核心\nz=4.50", "chr1:65,991,669", "INS 7,531 bp\n(完整前病毒)", "7.35%", "SOX5 [内含子]", "经典鸡豆冠形态与散热/防冻伤基因；西藏近 5,000 m 藏鸡达 44%–60%，r_bio18=-0.35。建议核查与经典 3.2kb 豆冠 CNV 的连锁及 eQTL 效应。"],
        ["SV000070261_A1", "29核心\nz=3.26", "chr4:13,705,116", "INS 7,530 bp\n(完整前病毒)", "8.52%", "TMEM164 [内含子]\nACSL4 (14.7kb)\nNXT2 (58.8kb)", "遍布 48 组 (227 携带者)，呈典型华南湿热渐变（贵州/广西/广东 45%–55%，r_bio1=+0.28, r_lat=-0.27）；ACSL4 控膜脂热应激，NXT2 为 Yuan 2026 明星基因。"],
        ["SV000037322_A1", "29核心\nz=4.80", "chr9:11,540,659", "INS 5,405 bp\n(截短前病毒)", "2.16%", "...18616\n(上游 1.8kb)", "29 TEV 中 RDA z 最高，赣南/湘南冬雨区高频 (E076 95%, E067 85%)；距上游 7.5kb 参考 RSV (SV000037321_A1) 仅 9.3 kb，需长读长核查是否互斥单倍型。"],
        ["SV000035225_A1", "TEV_190\nz=4.20", "chr1:187,753,417", "DEL 7,530 bp\n(参考携带)", "91.33%\n(缺失)", "TYR [内含子]", "【教科书级阳性对照】白羽肉鸡参考基因组携带的隐性白羽 (recessive white) 7.5 kb ALV-E 致病插入 (Chang et al., 2006)，91.3% 地方鸡无此插入，力证流程精度。"],
        ["SV000065263_A1", "TEV_190\nz=4.09", "chr2:125,979,780", "INS 3,615 bp\n(截短前病毒)", "1.83%", "CCNE2 (1.8kb)\nTP53INP1 (4.9kb)\nNDUFAF6 (32kb)", "青藏高原/横断山区特异插入 (E050 44%, 西藏 E016 29%, 林芝 18%, 迪庆 13%)；TP53INP1 调控氧化应激与线粒体自噬，契合高原低氧。"],
        ["SV000075859_A1", "TEV_190\nz=2.79", "chr18:2,860,162", "INS 5,163 bp\n(截短前病毒)", "7.91%", "CDRT1 (1.8kb)\nARHGAP44 (2.6kb)", "云南高原 (滇中/滇南 1,400–2,000 m) 极度富集 (E037/40/36/33 达 65%–75%)，直接落入双基因近端启动子区。"],
        ["SV000058757_A1", "GLS_41\nz=3.40", "chr2:10,948,763", "INS 7,530 bp\n(完整前病毒)", "0.53%", "基因稀疏区\n(106.7kb)", "极近期新生完整前病毒插入，16 携带者全部为杂合 (0 纯合)，同时过 group_spatial_GLS BH≤0.05。"],
        ["SV000037321_A1", "TEV_190\nz=2.43", "chr9:11,531,377", "DEL 7,530 bp\n(参考携带)", "75.12%\n(缺失)", "...18616 [外显子]\nZIC4 (44.9kb)", "参考基因组携带的 7.5 kb RSV，与 SV000037322_A1 相距仅 9.3 kb 且对 bio19 呈相反方向 (r=-0.255)。"],
    ]
    story.append(make_table(
        rsv_h, rsv_r,
        [25 * mm, 14 * mm, 23 * mm, 20 * mm, 11 * mm, 26 * mm, 57 * mm],
        center_cols={1, 3, 4}, star_rows={0, 1, 3}
    ))
    story.append(Spacer(1, 3.5 * mm))

    story.append(callout(
        "后续科研收尾建议与三格式交付文件服务器位置",
        [
            "1. 优先机制验证：将上述 Tier1 明星位点（特别是 SOX5、TMEM164/ACSL4、PARK2、CHORDC1、PTS/BCO2、ELOVL4、INPP5D）与 master 集群的 All_molQTL_mapping / ExQTL_mapping 做精确坐标/LD 共定位，补齐“完整 ERV 插入 → 基因表达/剪接调控 → 气候适应”因果链条。",
            "2. 严格排除 3 个 QC 警示位点：发表主图及正文重点故事建议剔除 SV000019624_A1（仅 2 组）、SV000022939_A1（100% 杂合）和 SV000010743_A1（AF 0.33%），并对 SV000037322_A1/SV000037321_A1 做长读长局部单倍型核查。",
            "3. 仓库示例交付目录：docs/tev_parallel_adaptation/",
            "4. 复现工作流目录：tev_parallel_adaptation/",
            "   包含：PDF 完整图文报告 (.pdf)、5 工作表 Excel 明细表 (.xlsx)、Markdown 完整报告 (.md) 及高清图表 (charts/)。",
        ],
    ))

    doc.build(story, onFirstPage=on_page, onLaterPages=on_page)
    print(f"Built PDF cleanly: {OUT_PDF} ({OUT_PDF.stat().st_size:,} bytes)")

if __name__ == "__main__":
    main()
