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

_ap = argparse.ArgumentParser(description="Build cross-regional parallel climate enrichment PDF report.")
_ap.add_argument("--data-dir", type=Path, default=MODULE_DIR / "example_data")
_ap.add_argument("--charts-dir", type=Path, default=MODULE_DIR / "output_py/charts")
_ap.add_argument("--out-pdf", type=Path, default=MODULE_DIR / "output_py/TEV29_parallel_enrichment_report.pdf")
_ap.add_argument("--font-path", type=str, default=None)
_args = _ap.parse_args()
BASE = _args.data_dir
OUT = _args.data_dir
CHARTS = _args.charts_dir
OUT_PDF = _args.out_pdf
OUT_PDF.parent.mkdir(parents=True, exist_ok=True)
pdfmetrics.registerFont(TTFont("UMing", _find_cjk_font(_args.font_path), subfontIndex=0))
FONT = "UMing"

NAVY = colors.HexColor("#1B365D")
STEEL = colors.HexColor("#2E5E8E")
LIGHT_BG = colors.HexColor("#F1F5F9")
ALT_ROW = colors.HexColor("#F8FAFC")
STAR_BG = colors.HexColor("#EBF5FB")
WARN_BG = colors.HexColor("#FFF7E6")
WARN_BAR = colors.HexColor("#D97706")
BORDER = colors.HexColor("#CBD5E1")
TEXT = colors.HexColor("#1E293B")
MUTED = colors.HexColor("#64748B")

def mk(name, size=8.6, lead=12.8, col=TEXT, align=TA_LEFT, sb=0, sa=3.0):
    return ParagraphStyle(name, fontName=FONT, fontSize=size, leading=lead, textColor=col, alignment=align, spaceBefore=sb, spaceAfter=sa, wordWrap="CJK")

S_TITLE = mk("Title", 16.0, 21.0, colors.white, sa=2.5)
S_SUB = mk("Sub", 8.6, 12.2, colors.HexColor("#DCE8F5"), sa=0)
S_H1 = mk("H1", 11.2, 15.0, NAVY, sb=5, sa=2.5)
S_H2 = mk("H2", 9.6, 13.0, STEEL, sb=4.5, sa=2.0)
S_BODY = mk("Body", 8.4, 12.6, TEXT, sa=2.8)
S_BUL = mk("Bul", 8.2, 12.2, TEXT, sa=2.2)
S_CAP = mk("Cap", 7.6, 10.8, MUTED, sb=2.0, sa=4.5)
S_TH = mk("TH", 7.3, 9.5, colors.white, TA_CENTER, sa=0)
S_TD = mk("TD", 7.0, 9.6, TEXT, TA_LEFT, sa=0)
S_TD_C = mk("TDC", 7.0, 9.6, TEXT, TA_CENTER, sa=0)

def P(t, st=S_BODY):
    return Paragraph(str(t).replace("\n", "<br/>"), st)

def banner():
    t = Table([
        [P("29 个气候适应 TEV 跨地理区域平行富集与气候趋同专题分析报告", S_TITLE)],
        [P("9 大主要地理区域 (n=58–314) · 空间距离 (km) + 遗传距离 (PC1–5) + 气候同向一致性检验 · 2026-12-09", S_SUB)],
    ], colWidths=[176 * mm])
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

def callout(title, lines, bg=LIGHT_BG, bar=STEEL):
    body = f"<font color='{bar.hexval()}'>■ {title}</font><br/>" + "<br/>".join(lines)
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

def make_table(headers, rows, widths, center_cols=None, star_rows=None, warn_rows=None):
    center_cols = set(center_cols or [])
    star_rows = set(star_rows or [])
    warn_rows = set(warn_rows or [])
    data = [[P(h, S_TH) for h in headers]]
    for r in rows:
        data.append([P(v, S_TD_C if i in center_cols else S_TD) for i, v in enumerate(r)])
    t = Table(data, colWidths=widths, repeatRows=1)
    st = [
        ("BACKGROUND", (0, 0), (-1, 0), NAVY),
        ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
        ("GRID", (0, 0), (-1, -1), 0.3, BORDER),
        ("TOPPADDING", (0, 0), (-1, -1), 3.0),
        ("BOTTOMPADDING", (0, 0), (-1, -1), 3.0),
        ("LEFTPADDING", (0, 0), (-1, -1), 3.5),
        ("RIGHTPADDING", (0, 0), (-1, -1), 3.5),
    ]
    for ri in range(1, len(data)):
        if (ri - 1) in warn_rows:
            st.append(("BACKGROUND", (0, ri), (-1, ri), WARN_BG))
        elif (ri - 1) in star_rows:
            st.append(("BACKGROUND", (0, ri), (-1, ri), STAR_BG))
        elif ri % 2 == 0:
            st.append(("BACKGROUND", (0, ri), (-1, ri), ALT_ROW))
    t.setStyle(TableStyle(st))
    return t

def on_page(canvas, doc):
    canvas.saveState()
    w, h = A4
    if doc.page > 1:
        canvas.setStrokeColor(BORDER)
        canvas.setLineWidth(0.45)
        canvas.line(17 * mm, h - 12 * mm, w - 17 * mm, h - 12 * mm)
        canvas.setFont(FONT, 7.2)
        canvas.setFillColor(MUTED)
        canvas.drawString(17 * mm, h - 10.2 * mm, "29 个气候适应 TEV 跨地理区域平行富集与气候趋同专题分析报告 (2026-12-09)")
        canvas.drawRightString(w - 17 * mm, h - 10.2 * mm, "Parallel / Convergent Geographic-Climate Adaptation")
    canvas.setStrokeColor(BORDER)
    canvas.setLineWidth(0.45)
    canvas.line(17 * mm, 12 * mm, w - 17 * mm, 12 * mm)
    canvas.setFont(FONT, 7.2)
    canvas.setFillColor(MUTED)
    canvas.drawString(17 * mm, 8.2 * mm, "数据基础：1,505 个体 / 84 环境组 / 9 大主要地理区 (n≥58) · 排除单点极小样本干扰")
    canvas.drawRightString(w - 17 * mm, 8.2 * mm, f"第 {doc.page} 页")
    canvas.restoreState()

def main():
    doc = SimpleDocTemplate(
        str(OUT_PDF), pagesize=A4,
        leftMargin=17 * mm, rightMargin=17 * mm,
        topMargin=15.5 * mm, bottomMargin=15.5 * mm,
        title="29 个气候适应 TEV 跨地理区域平行富集与气候趋同专题分析报告",
    )
    story = []

    # ==================== PAGE 1: Banner + Summary + 4 Patterns Table ====================
    story.append(banner())
    story.append(Spacer(1, 3.5 * mm))
    story.append(callout(
        "核心结论：20 / 26（76.9%）有效 TEV 存在明确的第二/第三独立地理区平行气候富集",
        [
            "• 为什么做跨区域平行验证？在景观基因组学（GEA）审稿中，最核心的质疑是“单区域群体历史/距离隔离（IBD）假阳性”。如果同一个 TEV 等位基因在地理相隔数千公里、遗传谱系独立的两个不同大区同时高频富集，且两地共享同一方向的极端气候条件，便构成了强有力的平行/趋同自然选择证据。",
            "• 严谨样本量控制：为避免极小样本单点（如南亚 E011, n=4）放大频率噪声，本分析以样本量 n ≥ 58 的 9 大主要地理区域（共覆盖 1,487/1,505 只鸡：北美 81、欧洲 58、西北高原 92、青藏高原 265、华北东北 208、云贵高原 273、华中华东 314、华南湿热 137、东南亚滇南 59）为评估基准，结合两区大圆地理距离 (km)、PC1–PC5 遗传距离与气候标准化 Z 值方向进行严格分级。",
            "• 总体格局（扣除 3 个 QC 警示位点后，26 个有效 TEV）：(1) 20 个（76.9%）存在明确的第二甚至第三独立区域的平行气候富集（含 7 个跨洲 6,600–12,200 km 级强平行位点、7 个高原/干旱双区平行位点、4 个季风湿热/湿润跨区平行位点、2 个冬干跨区平行位点）；(2) 4 个为单区域/邻近连续带特异（如青藏特异 6.3 kb Kronos 插入 KHDRBS2/CD99）；(3) 2 个（如 CHORDC1）存在部分跨气候带扩散。",
        ],
    ))
    story.append(Spacer(1, 3.5 * mm))

    story.append(h1_bar("一、四大跨区域平行气候富集模式总览"))
    story.append(Spacer(1, 2 * mm))
    pat_h = ["平行适应模式", "跨区地理距离与气候共性", "包含核心 TEV 数量与代表位点", "进化生物学意义"]
    pat_r = [
        ["模式 1：\n跨洲冷凉/少夏雨/低辐射/强冷风平行\n(最硬核趋同证据)", "相距 6,600–12,200 km\n欧洲 + 青藏/西北 + 北美\n共同特征：低夏雨(bio18)、雨季低辐射(srad_w)或冬季强冷风(wind_c)", "7 个强跨洲位点：\nSOX5 (7.5kb RSV)、ELOVL4 (3.0kb ERV3)、HS3ST5 邻近、PSMC3、PDE1C、STARD13、SV000033590_A1", "跨欧亚/北美大陆、不同遗传谱系 (PC距离 0.37–0.74) 在相同温带/高寒压力下独立保留同一 TEV，排除局部 IBD 假阳性。"],
        ["模式 2：\n青藏高原与西北高原/昆仑秦岭双区平行", "相距 750–1,000 km\n青藏 (3,256–4,954 m) + 新疆昆仑/秦岭/黄土高原 (1,361–1,736 m) + 云贵高原\n共同特征：高海拔低氧、严寒干燥", "7 个高原/干旱平行位点：\nPARK2 (4.2kb ERV2)、ARID2、PLEKHB2、PRTG、SV000031736_A1、SV000063514_A1、chr19 (SV000039840_A1)", "证明青藏高原高海拔 TEV 并非孤立单群漂变，而是在整个中国西部高寒/高原生态带同步被选择保留。"],
        ["模式 3：\n华南与东南亚/华东 (及欧洲海洋) 湿热/湿润平行", "相距 1,000–8,100 km\n华南湿热 + 东南亚/滇南热带 + 华东/东北亚季风 (或欧洲海洋湿润区)\n共同特征：多夏雨、无极干季", "4 个湿热/湿润平行位点：\nTMEM164/ACSL4/NXT2 (7.5kb RSV)、KMT2C、INPP5D/ATG16L2、SV000063815_A1", "支持南方热湿应激、膜脂流动性与湿润区病原免疫的跨区域平行选择。"],
        ["模式 4：\n云贵 + 青藏 + 西北/华北冬干平行", "相距 900–2,000 km\n云贵高原 + 青藏高原 + 西北/华北\n共同特征：冬季极少降水 (bio19 z=-0.50 至 -0.84)", "2 个冬干平行位点：\nPTS/BCO2 (201bp CR1 缺失)、SV000018589_A1 (Harbinger 插入)", "BCO2/PTS 变异在三大冬干区均超 42%–66%，而在冬雨充沛的华东/欧美显著低频。"],
    ]
    story.append(make_table(pat_h, pat_r, [34 * mm, 44 * mm, 48 * mm, 50 * mm], star_rows={0, 1}))
    story.append(Spacer(1, 3 * mm))

    story.append(h1_bar("二、9 大主要地理区域气候基线剖面（参照基准）"))
    story.append(Spacer(1, 1.5 * mm))
    reg_h = ["地理大区 (样本量)", "均海拔\n(m)", "年均温\n(°C)", "热季雨 bio18\n(mm)", "冷季雨 bio19\n(mm)", "干季汽压\n(kPa)", "湿季辐射\n(W/m²)", "冷季风\n(m/s)"]
    reg_r = [
        ["北美温带 NA (n=81)", "286", "11.1", "276 (z=-0.90)", "256 (z=+1.60)", "0.97", "153 (z=-1.22)", "4.08 (z=+1.93)"],
        ["欧洲温带/地中海 EU (n=58)", "46", "11.8", "171 (z=-1.47)", "213 (z=+1.19)", "1.31 (z=+1.39)", "120 (z=-2.21)", "3.97 (z=+1.80)"],
        ["西北干旱/黄土高原 NW (n=92)", "1,207", "10.8", "143 (z=-1.63)", "9 (z=-0.84)", "0.39 (z=-0.64)", "235 (z=+1.21)", "2.27"],
        ["青藏高原 >2800m (n=265)", "4,007 (z=+1.85)", "3.2", "352 (z=-0.49)", "30 (z=-0.63)", "0.21 (z=-1.03)", "190 (z=-0.14)", "2.83 (z=+0.51)"],
        ["华北/东北温带 NC (n=208)", "399", "11.7", "355 (z=-0.48)", "26 (z=-0.68)", "0.33", "210", "2.39"],
        ["云贵/横断高原 YG (n=273)", "1,868 (z=+0.39)", "15.2", "536", "44 (z=-0.50)", "0.68", "178 (z=-0.49)", "2.19"],
        ["华中/华东/西南盆地 EC (n=314)", "171", "16.9", "491 (z=+0.26)", "163 (z=+0.68)", "0.78", "205", "2.00"],
        ["华南/岭南湿热区 SC (n=137)", "238", "20.3", "704 (z=+1.40)", "147 (z=+0.53)", "1.08 (z=+0.88)", "194", "2.00"],
        ["东南亚/滇南热带 SEA (n=59)", "396", "24.0", "616 (z=+0.93)", "67", "1.55 (z=+1.93)", "198", "1.46"],
    ]
    story.append(make_table(reg_h, reg_r, [36*mm, 21*mm, 14*mm, 22*mm, 22*mm, 21*mm, 21*mm, 19*mm], center_cols={1,2,3,4,5,6,7}))

    story.append(PageBreak())

    # ==================== PAGE 2: Chart 3 (9-region AF Heatmap) ====================
    story.append(h1_bar("三、29 个 TEV 在 9 大地理区域的等位基因频率与气候一致性全景热图"))
    story.append(Spacer(1, 1.5 * mm))
    story.append(Image(str(CHARTS / "chart3_tev29_9region_af_heatmap.png"), width=176 * mm, height=138 * mm))
    story.append(P("图 1. 29 个 TEV 在 9 大主要地理区域的实际等位基因频率 (%) 与行内相对丰度热图。单元格内标有星号（*）表示该区域既满足高频富集、同时其区域气候均值 Z 值与该位点的全群气候相关方向同向一致（注：西北高原全区均海拔 1,207m 略低于因青藏样本拉高的全群均值 1,297m，但其核心携带亚组 E009/E050 海拔达 1,361–1,557m，z=+0.12 至 +0.18 为正向高海拔）。", S_CAP))
    story.append(callout(
        "热图一眼可见的三大地理–气候双峰/三峰热点",
        [
            "• 热点 1（图 1 中部 bio18 区块）：SV000026536_A1 (SOX5)、SV000019070_A1 (ELOVL4)、SV000018242_A1 (HS3ST5 邻近) 三者在左侧「欧洲 + 西北高原 + 青藏高原」齐亮星号（均属低夏雨冷凉区），而同一区块的 SV000070261_A1 (TMEM164/ACSL4) 和 SV000058487_A1 (KMT2C) 则精准在右侧「华南湿热 + 东南亚/华东」齐亮星号（高夏雨湿热区）——形成完美的镜像互补！",
            "• 热点 2（图 1 顶部 elev 区块）：PLEKHB2、ARID2、PARK2 等高原核心 TEV 在「青藏高原」与「西北高原」两列同步高亮（且在云贵高原可见延续），在华南/华东低地几乎全白（0%–1%）。",
            "• 热点 3（图 1 底部辐射与强风区块）：STARD13、PSMC3、PDE1C 在「北美/欧洲」与「青藏/云贵/华北」跨洲同步高亮，显示出跨大陆的气候趋同格局。",
        ],
    ))

    story.append(PageBreak())

    # ==================== PAGE 3: Chart 4 (6 Flagship Parallel Showcase) ====================
    story.append(h1_bar("四、6 个明星位点的跨区域气候–频率平行响应图谱"))
    story.append(Spacer(1, 2 * mm))
    story.append(Image(str(CHARTS / "chart4_parallel_showcase_6loci.png"), width=176 * mm, height=98 * mm))
    story.append(P("图 2. 6 个代表性跨大区平行适应 TEV 在 9 大地理区域的气候均值 vs 等位基因频率散点图（点大小对应区域样本量）。可见无论地理跨度达数千还是上万公里，不同大区均紧密落于同一条气候–频率响应直线上：例如 SOX5 与 ELOVL4 在低夏雨的欧洲/青藏/西北高频，TMEM164/ACSL4 在高夏雨的华南/东南亚高频，PARK2 集中于高海拔青藏/西北，PTS/BCO2 富集于冬干云贵/青藏/西北，PSMC3 富集于低湿季辐射的欧洲/北美/云贵。", S_CAP))

    story.append(Spacer(1, 2 * mm))
    story.append(h1_bar("五、代表性跨大区平行气候富集位点深度对比（主区 vs 第二/第三独立区）"))
    story.append(Spacer(1, 1.5 * mm))
    top_h = ["SV 位点 / 明星基因", "主导气候 (r)", "主富集大区 A (AF / 气候值)", "第二/第三独立区 B (AF / 气候值)", "地理距离 / PC距离", "平行适应证据评述"]
    top_r = [
        ["SV000026536_A1\nSOX5 (7.5kb RSV)", "bio18\n(-0.35)", "欧洲 EU\n59.5% (171mm, z=-1.47)", "青藏高原 13.4% (峰值60%, z=-1.21)\n西北高原 9.2% (143mm, z=-1.63)", "7,259 km\nPC=0.533", "【顶级跨洲三区平行】三大低夏雨/冷凉区平行高频，华南湿热区近 0%，强烈支持 SOX5 耐寒散热趋同选择。"],
        ["SV000019070_A1\nELOVL4 (3.0kb ERV3)", "bio18\n(-0.22)", "欧洲 EU\n13.8% (171mm, z=-1.47)", "青藏高原 11.1% (峰值30%, z=-0.67)\n华北 7.5% / 西北 7.1% (z=-1.63)", "7,627 km\nPC=0.370", "【跨洲四区平行】跨欧亚四大少夏雨冷凉区同步富集，与 ELOVL4 低温膜脂流动性机制一致。"],
        ["SV000070261_A1\nTMEM164/ACSL4\n(7.5kb RSV)", "bio18\n(+0.27)", "华南湿热 SC\n36.5% (704mm, z=+1.40)", "东南亚/滇南 SEA 16.9% (616mm, z=+0.93)\n华中华东 EC 11.3% (z=+0.26)", "~1,100 km\n低纬渐变", "【热湿季风平行】华南与东南亚两大热带/亚热带多雨区高频，高寒干燥区近 0%，与 SOX5 呈完美反向镜像。"],
        ["SV000017235_A1\nPARK2 (4.2kb ERV2)", "elev\n(+0.23)", "青藏高原\n5.5% (峰值26.5%, 4,410m)", "西北高原/秦岭 NW 7.6% (峰值E050=13%, 1,530m)", "753 km\nPC=0.407", "【双高原低氧平行】青藏与西北高寒山地共同富集（全群仅 1.5%），华南/华东近 0%，支持线粒体自噬高原适应。"],
        ["SV000024709_A1\nARID2 (767bp TcMar)", "elev\n(+0.23)", "西北高原 NW\n10.9% (E009=30%, 1,466m)", "青藏高原 7.2% (E016=35%, 4,573m)", "895 km\nPC=0.346", "【昆仑–青藏双区平行】新疆昆仑北麓与西藏 4,600m 藏鸡同步超 30% 高频，排除单一藏鸡群体漂变。"],
        ["SV000055786_A1\nPTS/BCO2 (201bp CR1)", "bio19\n(-0.31)", "云贵高原 YG\n65.9% (44mm, z=-0.50)", "青藏高原 53.4% (30mm, z=-0.63)\n西北高原 42.4% (9mm, z=-0.84)", "900–1,800 km\n三区冬干", "【三大冬干区平行】云贵、青藏、西北三个冬季极少雨区全线高富集，冬雨充沛的欧美/华东明显偏低。"],
        ["SV000050372_A1\nPSMC3 (53bp CR1)", "srad_w\n(-0.25)", "欧洲 EU\n56.0% (120 W/m², z=-2.21)", "北美 NA 51.9% (153, z=-1.22)\n云贵 YG 29.5% (178, z=-0.49)", "6,620 km\nPC=0.741", "【跨大西洋+云贵平行】三大雨季低太阳辐射（多云阴湿）区高度一致高频，遗传谱系距离大 (PC=0.74)。"],
        ["SV000060661_A1\nPDE1C (88bp CR1)", "wind_c\n(+0.26)", "北美 NA\n46.9% (4.1 m/s, z=+1.93)", "青藏高原 14.7% (2.8 m/s, z=+0.51)\n华北 NC 21.9% (E062=40%)", "11,998 km\nPC=0.578", "【跨太平洋强冷风平行】北美与青藏相距 1.2 万公里，均处于冬季强风寒压力区，支持血管微循环适应。"],
    ]
    story.append(make_table(top_h, top_r, [28*mm, 14*mm, 28*mm, 35*mm, 17*mm, 54*mm], center_cols={1, 4}, star_rows={0, 1, 2, 3}))

    story.append(PageBreak())

    # ==================== PAGE 4: Complete 29-Locus Parallel Audit & Distinction of Non-Parallel / QC ====================
    story.append(h1_bar("六、全部 29 个 TEV 跨区域平行性逐一审计表（含非平行与 QC 警示区分）"))
    story.append(P("本表严格基于 9 大主要地理区域 (n ≥ 58) 的频率与气候同向性给出每条 TEV 的最终平行适应等级（蓝底：强跨大区平行证据；黄底：QC 警示或疑似非气候基因流）。", S_CAP))

    all_h = ["#", "SV 位点 / 基因", "主导因子", "9大区最高频率 Top3（区域:AF%, 气候是否同向）", "平行适应审计分类"]
    all_r = [
        ["1", "SV000036823_A1 (PLEKHB2)", "elev (+)", "青藏:8.9%(同) | 西北:7.6%(峰值1,486m同) | 华东:3.7%(反)", "A2-青藏+西北双区平行 (947km)"],
        ["2", "SV000024709_A1 (ARID2)", "elev (+)", "西北:10.9%(E009=30%同) | 青藏:7.2%(E016=35%同)", "A2-青藏+西北双区平行 (895km)"],
        ["3", "SV000031736_A1 (lncRNA)", "elev (+)", "西北:13.0%(E050=33%同) | 青藏:5.7%(E022=32%同)", "A2-青藏+西北平行 (注:全杂合须核查)"],
        ["4", "SV000063514_A1 (基因间)", "elev (+)", "西北:17.4%(E009=32%同) | 青藏:10.2%(同) | 云贵:4.8%(同)", "A2-西北+青藏+云贵三高原平行"],
        ["5", "SV000017235_A1 (PARK2)", "elev (+)", "西北:7.6%(E050=13%同) | 青藏:5.5%(E016=26%同)", "A2-青藏+西北双高原平行 (753km)"],
        ["6", "SV000019495_A1 (KHDRBS2)", "elev (+)", "青藏:5.7%(E016=26%同) | 其余大区均 ≤1.1%", "B-青藏高原单区特异 (6.3kb Kronos)"],
        ["7", "SV000030864_A1 (lncRNA/CD99)", "elev (+)", "青藏:4.9%(E017=33%同) | 其余大区均 ≤1.5%", "B-青藏高原单区特异 (6.3kb Kronos)"],
        ["8", "SV000039840_A1 (chr19密集)", "elev (+)", "云贵:47.7%(同) | 青藏:31.9%(同) | 西北:23.6%(E012=57%同)", "A2-云贵+青藏+西北三高原平行"],
        ["9", "SV000059621_A1 (lncRNA)", "elev (+)", "青藏:76.2%(同) | 云贵:68.9%(同) | 北美:64.8%(反)", "C-两高原高频但北美亦高 (需控品种背景)"],
        ["10", "SV000026536_A1 (SOX5)", "bio18 (-)", "欧洲:59.5%(同) | 青藏:13.4%(同) | 西北:9.2%(同)", "A1-强跨洲三区平行 (7,259km, 明星)"],
        ["11", "SV000019070_A1 (ELOVL4)", "bio18 (-)", "欧洲:13.8%(同) | 青藏:11.1%(同) | 华北:7.5%(同) | 西北:7.1%(同)", "A1-强跨洲四区平行 (7,627km, 明星)"],
        ["12", "SV000058487_A1 (KMT2C)", "bio18 (+)", "华东:81.1%(同) | 东南亚:78.0%(同) | 华南:73.0%(同) | 日韩:100%(同)", "A1-强跨区季风湿热平行 (1,626km)"],
        ["13", "SV000073774_A1 (lncRNA)", "bio18 (+)", "华南:11.7%(E072=44%同) | 东南亚:1.7%(同)", "B-华南湿热单区特异"],
        ["14", "SV000018242_A1 (HS3ST5邻)", "bio18 (-)", "欧洲:30.2%(同) | 西北:21.7%(同) | 青藏:14.2%(同)", "A1-强跨洲三区平行 (7,000+km)"],
        ["15", "SV000070261_A1 (TMEM164/ACSL4)", "bio18 (+)", "华南:36.5%(同) | 东南亚:16.9%(同) | 华东:11.3%(同)", "A1-强华南+东南亚湿热平行 (明星)"],
        ["16", "SV000033590_A1 (基因间)", "bio18 (-)", "北美:65.4%(同) | 西北:57.6%(同) | 欧洲:50.0%(同)", "A1-强跨三洲少夏雨平行 (>10,000km)"],
        ["17", "SV000037322_A1 (chr9 RSV)", "bio19 (+)", "华东(赣湘):8.6%(E076=95%同) | 华南:3.3%(E077=45%同)", "B-赣湘冬雨连续带特异 (须查伴生对)"],
        ["18", "SV000055786_A1 (PTS/BCO2)", "bio19 (-)", "云贵:65.9%(同) | 青藏:53.4%(同) | 西北:42.4%(同)", "A2-云贵+青藏+西北三区冬干平行 (明星)"],
        ["19", "SV000018589_A1 (基因间)", "bio19 (-)", "云贵:54.6%(同) | 华北:45.7%(同) | 青藏:44.7%(同)", "A2-云贵+华北+青藏三区冬干平行"],
        ["20", "SV000010743_A1 (chr16 MHC)", "bio19 (+)", "欧洲:1.7%(同) | 其余大区均 ≤0.4% (全群仅10杂合)", "D-QC警示 (极低频 0.33%)"],
        ["21", "SV000019624_A1 (MCPH1/ANGPT2)", "bio19 (+)", "仅欧洲 E004 (100%) 与南亚 E011 (100%) 两点存在", "D-QC警示 (仅2组固定，易混杂)"],
        ["22", "SV000022939_A1 (22.8kb CR1)", "bio19 (-)", "各大区均 ~50% (1,490 携带者 0 纯合)", "D-QC警示 (疑似重复区假杂合)"],
        ["23", "SV000035208_A1 (CHORDC1)", "bio7 (+)", "华北:30.3%(同) | 华南:15.7%(反) | 华东:11.1%(同)", "C-华北主峰，但华南存在反向次峰"],
        ["24", "SV000009020_A1 (PRTG)", "vapr_d (-)", "西北:65.8%(同) | 青藏:65.5%(同) | 云贵:60.3%(中性)", "A2-西北+青藏极干区平行"],
        ["25", "SV000036779_A1 (INPP5D/ATG16L2)", "vapr_d (+)", "欧洲:94.8%(同) | 华南:85.8%(同) | 东南亚:83.9%(同)", "A1-强跨洲欧+华南+东南亚湿润平行"],
        ["26", "SV000063815_A1 (lncRNA)", "vapr_d (+)", "华南:68.6%(同) | 欧洲:57.8%(同) | 华东:52.5%(同)", "A1-强跨洲华南+欧洲湿润平行"],
        ["27", "SV000034200_A1 (STARD13)", "srad_w (-)", "北美:41.4%(同) | 西北:15.8%(反) | 青藏:9.6%(同)", "A1-跨洲北美+青藏/云贵平行 (12,233km)"],
        ["28", "SV000050372_A1 (PSMC3)", "srad_w (-)", "欧洲:56.0%(同) | 北美:51.9%(同) | 云贵:29.5%(同)", "A1-强跨洲欧+北美+云贵平行 (6,620km)"],
        ["29", "SV000060661_A1 (PDE1C)", "wind_c (+)", "北美:46.9%(同) | 华北:21.9%(同) | 青藏:14.7%(同)", "A1-强跨洲北美+青藏/华北平行 (11,998km)"],
    ]
    star_s = {0, 1, 4, 9, 10, 11, 13, 14, 15, 17, 24, 27, 28}
    warn_s = {8, 19, 20, 21, 22}
    story.append(make_table(all_h, all_r, [6*mm, 34*mm, 15*mm, 73*mm, 48*mm], center_cols={0, 2}, star_rows=star_s, warn_rows=warn_s))
    story.append(Spacer(1, 2.5 * mm))
    story.append(callout(
        "审稿防御与写作建议（如何区分“真正趋同选择”vs“古老多态/商业品种渗入”）",
        [
            "1. 最硬核的跨洲趋同主推清单：SOX5 (欧+青藏+西北, 7,259 km)、ELOVL4 (欧+青藏+华北+西北, 7,627 km)、TMEM164/ACSL4 (华南+东南亚湿热)、PARK2 & ARID2 (青藏+西北高寒)、PTS/BCO2 (云贵+青藏+西北冬干)、PSMC3 & PDE1C (欧美+青藏/云贵)。",
            "2. 必须补做的一步“进化起源区分”：跨洲共享同一 7.5 kb 完整插入（如 SOX5 在欧洲与西藏同频）在进化上通常有两种机制：(a) 古老共同祖先多态性（standing variation）在两地独立受正选择拉升；(b) 历史上欧亚丝路/近代商业品种单向渗入后在相似气候下被保留。后续只需对比两地携带者在该插入两侧 ±50 kb 的单倍型树（Haplotype Network / EHH），即可彻底区分这两种机制！",
        ],
        bg=WARN_BG, bar=WARN_BAR,
    ))

    doc.build(story, onFirstPage=on_page, onLaterPages=on_page)
    print(f"Built Parallel PDF cleanly: {OUT_PDF} ({OUT_PDF.stat().st_size:,} bytes)")

if __name__ == "__main__":
    main()
