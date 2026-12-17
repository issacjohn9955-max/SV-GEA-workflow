from io import BytesIO
from pathlib import Path
from PIL import Image as PILImage
from reportlab.lib import colors
from reportlab.lib.enums import TA_CENTER, TA_LEFT
from reportlab.lib.pagesizes import A4, landscape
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

_ap = argparse.ArgumentParser(description="Compile 12 Python Module 1 figures into a landscape PDF atlas.")
_ap.add_argument("--fig-dir", type=Path, default=MODULE_DIR / "output_py/Module1_figures")
_ap.add_argument("--out-pdf", type=Path, default=MODULE_DIR / "output_py/Module1_python_atlas.pdf")
_ap.add_argument("--font-path", type=str, default=None)
_args = _ap.parse_args()
BASE = MODULE_DIR
OUT = _args.out_pdf.parent
FIG_DIR = _args.fig_dir
OUT_PDF = _args.out_pdf
OUT_PDF.parent.mkdir(parents=True, exist_ok=True)
pdfmetrics.registerFont(TTFont("UMing", _find_cjk_font(_args.font_path), subfontIndex=0))
FONT = "UMing"

NAVY = colors.HexColor("#1B365D")
STEEL = colors.HexColor("#2E5E8E")
LIGHT_BG = colors.HexColor("#F1F5F9")
ALT_ROW = colors.HexColor("#F8FAFC")
STAR_BG = colors.HexColor("#EBF5FB")
BORDER = colors.HexColor("#CBD5E1")
TEXT = colors.HexColor("#1E293B")
MUTED = colors.HexColor("#64748B")

PAGE_W, PAGE_H = landscape(A4)
MARGIN_X = 12 * mm
MARGIN_Y = 11 * mm
CONTENT_W = PAGE_W - 2 * MARGIN_X

def mk(name, size=8.5, lead=12.2, col=TEXT, align=TA_LEFT, sb=0, sa=2.5):
    return ParagraphStyle(name, fontName=FONT, fontSize=size, leading=lead, textColor=col, alignment=align, spaceBefore=sb, spaceAfter=sa, wordWrap="CJK")

S_TITLE = mk("Title", 16.5, 21.0, colors.white, sa=2)
S_SUB = mk("Sub", 8.8, 12.0, colors.HexColor("#DCE8F5"), sa=0)
S_H1 = mk("H1", 10.8, 14.2, NAVY, sb=3, sa=2)
S_BODY = mk("Body", 8.4, 12.2, TEXT, sa=2.2)
S_CAP = mk("Cap", 8.0, 11.4, MUTED, sb=2, sa=0)
S_TH = mk("TH", 7.6, 9.8, colors.white, TA_CENTER, sa=0)
S_TD = mk("TD", 7.3, 9.8, TEXT, TA_LEFT, sa=0)
S_TDC = mk("TDC", 7.3, 9.8, TEXT, TA_CENTER, sa=0)

def P(t, st=S_BODY):
    return Paragraph(str(t).replace("\n", "<br/>"), st)

def fit_image(img_path, max_w, max_h):
    with PILImage.open(img_path) as im:
        im = im.convert("RGB")
        w, h = im.size
        if w > 2400:
            nh = int(round(h * 2400 / w))
            im = im.resize((2400, nh), PILImage.LANCZOS)
            w, h = im.size
        buf = BytesIO()
        im.save(buf, format="JPEG", quality=92, optimize=True)
        buf.seek(0)
    scale = min(max_w / w, max_h / h)
    return Image(buf, width=w * scale, height=h * scale)

def on_page(canvas, doc):
    canvas.saveState()
    w, h = landscape(A4)
    canvas.setStrokeColor(BORDER)
    canvas.setLineWidth(0.45)
    canvas.line(MARGIN_X, 9.5 * mm, w - MARGIN_X, 9.5 * mm)
    canvas.setFont(FONT, 7.2)
    canvas.setFillColor(MUTED)
    canvas.drawString(MARGIN_X, 6.2 * mm, "模式 1 跨洲平行气候适应 7 位点完整图谱与地图集 · 1,505 个体 / 84 环境组 / 66,082 SV · 对标 SV-GEA-workflow 出版规范")
    canvas.drawRightString(w - MARGIN_X, 6.2 * mm, f"第 {doc.page} 页")
    canvas.restoreState()

FIGURES = [
    ("FigM1_01_climate_drivers_world_china_maps.png",
     "图 1. 模式 1 三大主导气候因子（bio18、srad_wettest、wind_coldest）全球与中国精细地理分布地图",
     "采用 SV-GEA-workflow 内建 Natural Earth 50M 地形阴影底图、世界国界与中国省界/海疆线矢量绘制。左列为全球 84 个环境组（点面积正比于群体样本量）及跨洲气候趋同弧线，右列为中国及青藏/西北/云贵高原局部放大。直观呈现欧洲、北美与青藏/西北/云贵在低夏雨、雨季低辐射与冬季强冷风上的跨洲气候共性。"),
    ("FigM1_02_7loci_global_pie_maps_overview.png",
     "图 2. 模式 1 全部 7 个跨洲平行气候适应 TEV 全球等位基因频率饼图与大圆趋同连线全景图",
     "每个群体以按 √n 缩放的饼图展示 ALT 适应等位基因频率（彩色扇区）与 REF 频率（浅白扇区），蓝色虚线标注跨洲平行富集区之间的大圆地理距离（6,620–12,233 km）与全基因组 SV PC1–PC5 遗传谱系距离（0.37–0.74）。"),
    ("FigM1_03_7loci_china_plateau_detail_maps.png",
     "图 3. 模式 1 全部 7 个跨洲平行 TEV 中国及青藏/西北/云贵高原省界精细地图与 6 大区频率对比",
     "基于中国省界与海疆线标准底图放大展示国内群体精细频率分布，并标注各核心峰值群体（如西藏 E013=60%、E017=50%、新疆 E009=38%、云南 E041=61%、华北 E062=40%）；子图 (H) 给出中国 6 大生态区实际等位基因频率对比，清晰呈现北方/高原高频与华南湿热低频的强烈反差。"),
    ("FigM1_04_partial_RDA_and_genome_manhattan.png",
     "图 4. 个体级偏 RDA 排序双标图、多环境 LFMM2_GC 关联证据矩阵与 66,082-SV 全基因组曼哈顿图",
     "对标 SV-GEA-workflow Fig. 3。(A) N=1,505 个体控制 PC1–PC5 后的偏 RDA1 vs RDA2 排序，标出 7 个 VIF<5 气候向量与模式 1 七大 TEV 载荷位置；(B) 七个位点跨 14 个核心气候变量的 LFMM2_GC -log10(P) 证据矩阵；(C) 39 条常染色体 66,082 个 SV 的偏 RDA |z| 全基因组曼哈顿图，精确定位 590 个 RDA 候选与模式 1 七大跨洲明星 TEV。"),
    ("FigM1_05_PCA_genetic_independence_7loci.png",
     "图 5. 遗传谱系独立性验证：全基因组 SV PCA (PC1 vs PC2) 上的等位基因携带者分布",
     "对标 SV-GEA-workflow Fig. 1 genomewide_pca。(A) 1,505 只鸡按 9 大地理区着色，北美（右上蓝簇）、欧洲（左上橙簇）与中国地方鸡（中下部）在 PC1–PC2 上彻底分离；(B–H) 逐一叠加 7 个 TEV 的杂合（0/1）与纯合（1/1）携带者，直接证实欧美携带者与青藏/西北/云贵携带者分属完全独立的遗传谱系簇。"),
    ("FigM1_06_locus_SOX5_SV000026536_A1.png",
     "图 6. 明星位点深度图谱 (1/7)：SV000026536_A1 | SOX5 内含子 7.5 kb RSV_INT 插入（bio18 r=-0.35）",
     "对标 SV-GEA-workflow Fig. 4 升级版。整合全球饼图地图与 7,259 km 欧–藏连线 (A)、中国省界放大 (B)、84 组 bio18 气候响应曲线 (C)、SV PCA 谱系独立性 (D)、9 大区气候同向柱图 (E)、Chr1 ±350 kb 关联峰/LD 与 SOX5 基因外显子结构 (F) 及 Top-8 气候因子 LFMM2_GC 森林图 (G)。"),
    ("FigM1_07_locus_ELOVL4_SV000019070_A1.png",
     "图 7. 明星位点深度图谱 (2/7)：SV000019070_A1 | ELOVL4 上游 9.9 kb 3.0 kb ERV3 插入（bio18 r=-0.22）",
     "呈现欧洲（13.8%）+ 青藏（11.1%）+ 华北（7.5%）+ 西北（7.1%）跨欧亚四区 7,627 km 平行富集；基因结构轨 (F) 显示该 3.0 kb 完整 GGERVL-A 插入精准落于 TTK 与超长链脂肪酸延长酶 ELOVL4 之间的上游顺式调控区。"),
    ("FigM1_08_locus_HS3ST5_SV000018242_A1.png",
     "图 8. 候选位点深度图谱 (3/7)：SV000018242_A1 | HS3ST5 上游 22.6 kb 122 bp DNA/TcMar 缺失（bio18 r=-0.24）",
     "呈现欧洲（30.2%）+ 西北高原（21.7%, E009=38%）+ 青藏高原（14.2%, E017=50%）跨欧亚三区 6,996 km 低夏雨平行富集，与 SOX5、ELOVL4 构成同步冷凉少夏雨适应模块。"),
    ("FigM1_09_locus_chr1_164p9Mb_SV000033590_A1.png",
     "图 9. 候选位点深度图谱 (4/7)：SV000033590_A1 | Chr1:164.9Mb 100 bp ERV3 插入（bio18 r=-0.21）",
     "全群广布型多态（84/84 组，AF=42.8%），在北美温带（65.4%）、西北高原（57.6%）与欧洲（50.0%）三大少夏雨温带大陆跨三洲同步高频（>10,000 km），在华南/东南亚湿热区降至 29%–37%。"),
    ("FigM1_10_locus_PSMC3_SV000050372_A1.png",
     "图 10. 明星位点深度图谱 (5/7)：SV000050372_A1 | PSMC3 内含子 53 bp CR1 缺失（srad_wettest r=-0.25）",
     "跨大西洋（欧洲 56.0% + 北美 51.9%，相距 6,620 km，遗传 PC 距离高达 0.74）并延伸至云贵高原（29.5%，峰值 E041=61%）的三区雨季低辐射平行富集；Chr5 基因轨 (F) 精准定位至 26S 蛋白酶体亚基 PSMC3 内含子（紧邻 RAPSN）。"),
    ("FigM1_11_locus_PDE1C_SV000060661_A1.png",
     "图 11. 明星位点深度图谱 (6/7)：SV000060661_A1 | PDE1C 内含子 88 bp CR1 缺失（wind_coldest r=+0.26）",
     "北美高风寒区（46.9%，E002=79%）与华北（21.9%，E062=40%）/ 青藏高原（14.7%，E013=32%）相距 11,998 km 跨太平洋平行富集；Chr2 基因轨 (F) 精准落入血管舒张调控基因 PDE1C 内含子。"),
    ("FigM1_12_locus_STARD13_SV000034200_A1.png",
     "图 12. 候选位点深度图谱 (7/7)：SV000034200_A1 | STARD13 内含子 1,359 bp CR1 插入（srad_wettest r=-0.22）",
     "北美低湿季辐射区（41.4%，E002=52%）与青藏（9.6%，E029=35%）/ 云贵（8.4%）相距 12,233 km 跨洲平行；Chr1 基因轨 (F) 精准落入 RhoGAP 信号调控基因 STARD13 长内含子。"),
]

def main():
    doc = SimpleDocTemplate(
        str(OUT_PDF), pagesize=landscape(A4),
        leftMargin=MARGIN_X, rightMargin=MARGIN_X,
        topMargin=MARGIN_Y, bottomMargin=13 * mm,
        title="模式 1 跨洲平行气候适应 7 位点完整图谱与地图集",
    )
    story = []

    # ==================== PAGE 1: Cover Banner + Summary Table + Atlas Index ====================
    ban = Table([
        [P("模式 1：跨洲平行气候适应 7 大核心 TEV 完整图谱与出版级地图集", S_TITLE)],
        [P("冷凉 / 少夏雨 (bio18-) · 雨季低辐射 (srad_wettest-) · 冬季强冷风 (wind_coldest+)  |  对标 SV-GEA-workflow Fig. 1–4 规范  |  2026-12-09", S_SUB)],
    ], colWidths=[CONTENT_W])
    ban.setStyle(TableStyle([
        ("BACKGROUND", (0, 0), (-1, -1), NAVY),
        ("TOPPADDING", (0, 0), (-1, 0), 9), ("BOTTOMPADDING", (0, 0), (-1, 0), 2),
        ("TOPPADDING", (0, 1), (-1, 1), 1), ("BOTTOMPADDING", (0, 1), (-1, 1), 8),
        ("LEFTPADDING", (0, 0), (-1, -1), 11), ("RIGHTPADDING", (0, 0), (-1, -1), 11),
    ]))
    story.append(ban)
    story.append(Spacer(1, 3.5 * mm))
    story.append(P("本图集聚焦于 29 个高置信气候适应 TEV 中最硬核的「模式 1：跨洲平行适应模块」（7 个位点），完整复刻并升级了 GitHub 仓库 SV-GEA-workflow 的全部图件类型（Natural Earth 50M 地形阴影全球地图、中国省界与海疆线放大地图、等位基因频率饼图与大圆趋同连线、个体级偏 RDA 双标图与 66,082-SV 全基因组曼哈顿图、多环境 LFMM2_GC 证据矩阵、SV PCA 遗传谱系独立性验证图、局部 ±350 kb 关联峰 + 配对剂量 LD + Ensembl GRCg7b 外显子基因结构轨及 Top-8 气候效应森林图）。", S_BODY))
    story.append(Spacer(1, 2.5 * mm))

    story.append(P("表 1. 模式 1 七个跨洲平行气候适应 TEV 核心统计与地理–气候趋同总表", S_H1))
    th = ["#", "SV 位点 / 坐标", "核心基因与位置", "TE 家族与长度", "主导气候 (r / z)", "主富集区 A (AF / 气候Z)", "第二/三独立区 B (AF / 气候Z)", "跨区距离 / PC距离", "核心生物学机制"]
    tr = [
        ["1", "SV000026536_A1\nchr1:65.99 Mb", "SOX5\n内含子", "LTR/ERV2 RSV_INT\n7,531 bp INS", "bio18 (-)\nr=-0.35, z=4.50", "欧洲 59.5%\n(z=-1.47)", "青藏 13.4% (峰60%, z=-1.21)\n西北 9.2% (z=-1.63)", "7,259 km\nPC=0.533", "鸡豆冠散热/耐寒发育经典调控基因，冷凉少夏雨跨洲趋同"],
        ["2", "SV000019070_A1\nchr3:78.95 Mb", "ELOVL4\n上游 9.9 kb", "LTR/ERV3 GGERVL\n3,047 bp INS", "bio18 (-)\nr=-0.22, z=4.29", "欧洲 13.8%\n(z=-1.47)", "青藏 11.1% (z=-0.67)\n华北 7.5% / 西北 7.1%", "7,627 km\nPC=0.370", "超长链多不饱和脂肪酸合成，维持低温细胞膜脂流动性"],
        ["3", "SV000018242_A1\nchr3:64.35 Mb", "HS3ST5\n上游 22.6 kb", "DNA/TcMar\n122 bp DEL", "bio18 (-)\nr=-0.24, z=3.72", "欧洲 30.2%\n(z=-1.47)", "西北 21.7% (z=-1.35)\n青藏 14.2% (峰50%)", "6,996 km\nPC=0.482", "硫酸乙酰肝素修饰酶邻近，与 SOX5/ELOVL4 同步冷凉三峰"],
        ["4", "SV000033590_A1\nchr1:164.86 Mb", "远端基因间\n(snoRNA 94kb)", "LTR/ERV3\n100 bp INS", "bio18 (-)\nr=-0.21, z=3.13", "北美 65.4%\n(z=-0.90)", "西北 57.6% (z=-1.63)\n欧洲 50.0% (z=-1.47)", ">10,000 km\n跨三洲", "全群广布古老多态，跨北美/欧洲/西北少夏雨区同步高富集"],
        ["5", "SV000050372_A1\nchr5:22.41 Mb", "PSMC3\n内含子", "LINE/CR1\n53 bp DEL", "srad_w (-)\nr=-0.25, z=3.17", "欧洲 56.0%\n(z=-2.21)", "北美 51.9% (z=-1.22)\n云贵 29.5% (z=-0.49)", "6,620 km\nPC=0.741", "26S 蛋白酶体亚基（邻 RAPSN），雨季低辐射阴湿区稳态修复"],
        ["6", "SV000060661_A1\nchr2:48.14 Mb", "PDE1C\n内含子", "LINE/CR1\n88 bp DEL", "wind_c (+)\nr=+0.26, z=4.05", "北美 46.9%\n(z=+1.93)", "华北 21.9% (峰40%)\n青藏 14.7% (z=+0.51)", "11,998 km\nPC=0.578", "钙调磷酸二酯酶，调控血管舒张与强冷风微循环产热/保温"],
        ["7", "SV000034200_A1\nchr1:173.90 Mb", "STARD13\n内含子", "LINE/CR1\n1,359 bp INS", "srad_w (-)\nr=-0.22, z=3.68", "北美 41.4%\n(z=-1.22)", "青藏 9.6% (z=-0.30)\n云贵 8.4% (z=-0.58)", "12,233 km\nPC=0.546", "RhoGAP 细胞骨架信号调控，北美与西南高原低辐射跨洲平行"],
    ]
    t1 = Table([[P(h, S_TH) for h in th]] + [[P(v, S_TDC if i in (0, 4, 7) else S_TD) for i, v in enumerate(r)] for r in tr],
               colWidths=[7*mm, 29*mm, 24*mm, 28*mm, 25*mm, 27*mm, 44*mm, 23*mm, 66*mm], repeatRows=1)
    st1 = [
        ("BACKGROUND", (0, 0), (-1, 0), NAVY), ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
        ("GRID", (0, 0), (-1, -1), 0.35, BORDER),
        ("TOPPADDING", (0, 0), (-1, -1), 3.2), ("BOTTOMPADDING", (0, 0), (-1, -1), 3.2),
        ("LEFTPADDING", (0, 0), (-1, -1), 3.5), ("RIGHTPADDING", (0, 0), (-1, -1), 3.5),
    ]
    for ri in range(1, len(tr) + 1):
        st1.append(("BACKGROUND", (0, ri), (-1, ri), STAR_BG if ri in (1, 2, 5, 6) else (ALT_ROW if ri % 2 == 0 else colors.white)))
    t1.setStyle(TableStyle(st1))
    story.append(t1)
    story.append(Spacer(1, 3.5 * mm))

    story.append(P("图集目录（第 2–13 页，每页 1 张全幅高清大图；所有独立 PNG/矢量 PDF 均存放于 Module1_figures/）", S_H1))
    idx_rows = []
    for k in range(0, len(FIGURES), 2):
        f1 = FIGURES[k]
        c1 = f"第 {k+2} 页 · {f1[1]}"
        c2 = f"第 {k+3} 页 · {FIGURES[k+1][1]}" if k + 1 < len(FIGURES) else ""
        idx_rows.append([P(c1, S_TD), P(c2, S_TD)])
    t_idx = Table(idx_rows, colWidths=[CONTENT_W / 2, CONTENT_W / 2])
    t_idx.setStyle(TableStyle([
        ("BACKGROUND", (0, 0), (-1, -1), LIGHT_BG),
        ("GRID", (0, 0), (-1, -1), 0.3, BORDER),
        ("TOPPADDING", (0, 0), (-1, -1), 3.0), ("BOTTOMPADDING", (0, 0), (-1, -1), 3.0),
        ("LEFTPADDING", (0, 0), (-1, -1), 5), ("RIGHTPADDING", (0, 0), (-1, -1), 5),
    ]))
    story.append(t_idx)

    # ==================== PAGES 2–13: ONE FULL LANDSCAPE PAGE PER FIGURE ====================
    for fname, title, caption in FIGURES:
        story.append(PageBreak())
        hdr = Table([[P(title, S_H1)]], colWidths=[CONTENT_W])
        hdr.setStyle(TableStyle([
            ("LINEBELOW", (0, 0), (-1, 0), 1.1, STEEL),
            ("TOPPADDING", (0, 0), (-1, -1), 0), ("BOTTOMPADDING", (0, 0), (-1, -1), 2),
            ("LEFTPADDING", (0, 0), (-1, -1), 0), ("RIGHTPADDING", (0, 0), (-1, -1), 0),
        ]))
        story.append(hdr)
        story.append(Spacer(1, 1.8 * mm))
        img = fit_image(FIG_DIR / fname, max_w=CONTENT_W, max_h=156 * mm)
        img.hAlign = "CENTER"
        story.append(img)
        story.append(Spacer(1, 1.5 * mm))
        story.append(P(caption, S_CAP))

    doc.build(story, onFirstPage=on_page, onLaterPages=on_page)
    print(f"Built Module 1 Atlas PDF cleanly: {OUT_PDF} ({OUT_PDF.stat().st_size:,} bytes)")

if __name__ == "__main__":
    main()
