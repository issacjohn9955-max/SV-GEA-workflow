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

_ap = argparse.ArgumentParser(description="Compile Chinese professional analysis + 12 R English publication figures into a 14-page PDF atlas.")
_ap.add_argument("--fig-dir", type=Path, default=MODULE_DIR / "output_R")
_ap.add_argument("--out-pdf", type=Path, default=MODULE_DIR / "output_py/Module1_Chinese_Analysis_R_English_Atlas.pdf")
_ap.add_argument("--font-path", type=str, default=None)
_args = _ap.parse_args()
BASE = MODULE_DIR
R_DIR = MODULE_DIR / "plotting_R"
FIG_DIR = _args.fig_dir
OUT = _args.out_pdf.parent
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
CODE_BG = colors.HexColor("#0F172A")
BORDER = colors.HexColor("#CBD5E1")
TEXT = colors.HexColor("#1E293B")
MUTED = colors.HexColor("#64748B")

PAGE_W, PAGE_H = landscape(A4)
MARGIN_X = 12 * mm
MARGIN_Y = 10.5 * mm
CONTENT_W = PAGE_W - 2 * MARGIN_X

def mk(name, size=8.4, lead=12.0, col=TEXT, align=TA_LEFT, sb=0, sa=2.2):
    return ParagraphStyle(name, fontName=FONT, fontSize=size, leading=lead, textColor=col, alignment=align, spaceBefore=sb, spaceAfter=sa, wordWrap="CJK")

S_TITLE = mk("Title", 16.0, 20.5, colors.white, sa=2)
S_SUB   = mk("Sub", 8.6, 11.8, colors.HexColor("#DCE8F5"), sa=0)
S_H1    = mk("H1", 10.6, 14.0, NAVY, sb=3, sa=2)
S_H2    = mk("H2", 9.3, 12.6, STEEL, sb=2.5, sa=1.5)
S_BODY  = mk("Body", 8.3, 12.0, TEXT, sa=2.0)
S_BUL   = mk("Bul", 8.0, 11.6, TEXT, sa=1.8)
S_CAP   = mk("Cap", 7.9, 11.4, TEXT, sb=1.5, sa=0)
S_CODE  = mk("Code", 7.6, 10.8, colors.HexColor("#E2E8F0"), sa=0)
S_TH    = mk("TH", 7.5, 9.6, colors.white, TA_CENTER, sa=0)
S_TD    = mk("TD", 7.2, 9.6, TEXT, TA_LEFT, sa=0)
S_TDC   = mk("TDC", 7.2, 9.6, TEXT, TA_CENTER, sa=0)

def P(t, st=S_BODY):
    return Paragraph(str(t).replace("\n", "<br/>"), st)

def callout(title, lines, bg=LIGHT_BG, bar=STEEL):
    body = f"<font color='{bar.hexval()}'>■ {title}</font><br/>" + "<br/>".join(lines)
    t = Table([[P(body, S_BUL)]], colWidths=[CONTENT_W])
    t.setStyle(TableStyle([
        ("BACKGROUND", (0, 0), (-1, -1), bg),
        ("LINEBEFORE", (0, 0), (0, -1), 3.0, bar),
        ("TOPPADDING", (0, 0), (-1, -1), 5), ("BOTTOMPADDING", (0, 0), (-1, -1), 5),
        ("LEFTPADDING", (0, 0), (-1, -1), 8), ("RIGHTPADDING", (0, 0), (-1, -1), 8),
    ]))
    return t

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
    canvas.line(MARGIN_X, 9.2 * mm, w - MARGIN_X, 9.2 * mm)
    canvas.setFont(FONT, 7.1)
    canvas.setFillColor(MUTED)
    canvas.drawString(MARGIN_X, 6.0 * mm, "模式 1 跨洲平行适应 7 位点 · 中文专业解析 + 等价 R 语言（ggplot2/sf/scatterpie）全英文出版图集")
    canvas.drawRightString(w - MARGIN_X, 6.0 * mm, f"第 {doc.page} 页")
    canvas.restoreState()

FIGURES = [
    ("FigM1_01_climate_drivers_world_china_maps_R.png",
     "图 1. 模式 1 三大主导气候因子（bio18、srad_wettest、wind_coldest）全球与中国省界精细地图（R / ggplot2 + sf）",
     "【专业解析】基于 SV-GEA-workflow 内建 Natural Earth 50M 地形阴影图与世界国界/中国省界/海疆线矢量绘制。左列为全球 84 个环境组（气泡面积正比于群体样本量），右列为中国及青藏/西北/云贵高原局部放大。可见三大跨洲气候共性：(A) 欧洲（171 mm, z=-1.47）、中国西北高原（143 mm, z=-1.63）与青藏高原（352 mm, z=-0.49）均呈显著低夏雨冷凉特征，与华南/东南亚湿热季风区（616–704 mm）形成极端对照；(B) 欧洲（120 W/m²）、北美（153 W/m²）与云贵/青藏高原（178–190 W/m²）共享雨季多云低太阳辐射特征；(C) 北美（4.08 m/s）、欧洲（3.97 m/s）与青藏高原（2.79 m/s）同处冬季强冷风风寒压力带。"),
    ("FigM1_02_7loci_global_pie_maps_overview_R.png",
     "图 2. 模式 1 全部 7 个跨洲平行气候适应 TEV 全球等位基因频率饼图与大圆趋同连线全景（R / scatterpie）",
     "【专业解析】用 R scatterpie 在全球地图上直观展示 84 个环境组的 ALT 适应等位基因频率（彩色扇区）与 REF 频率（浅白扇区），饼图半径按 √n 缩放。蓝色虚线标注跨洲平行富集区之间的大圆地理距离（6,620–12,233 km）与全基因组 SV PC1–PC5 遗传距离（0.37–0.74）。肉眼即可清晰看出三大跨洲平行热点：(1) SOX5、ELOVL4、HS3ST5 在欧洲与青藏/西北两极同步点亮；(2) chr1:164.9Mb 横跨北美–欧洲–西北三洲少夏雨带；(3) PSMC3、PDE1C、STARD13 在北美/欧洲与青藏/云贵/华北跨大洋同步富集。"),
    ("FigM1_03_7loci_china_plateau_detail_maps_R.png",
     "图 3. 模式 1 全部 7 个 TEV 中国及青藏/西北/云贵高原省界精细地图与 6 大区频率热图（R / sf + scatterpie）",
     "【专业解析】放大中国及周边区域（72°E–136°E, 15°N–54°N，含完整省界与海疆线），标注国内代表性高富集群体（如 SOX5 在西藏 E013 达 60%、新疆 E009 达 30%；ELOVL4 在陕甘 E054 达 42%、川西 E039 达 30%；HS3ST5 在西藏 E017 达 50%；PSMC3 在凉山 E041 达 61%；PDE1C 在新疆 E015 达 42%、华北 E062 达 40%）。右下子图 (H) 汇总中国 6 大生态区实际等位基因频率，直观呈现“西北/青藏/华北/云贵高频、华南湿热区近零或低谷”的强烈气候梯度反差。"),
    ("FigM1_04_partial_RDA_and_genome_manhattan_R.png",
     "图 4. 个体级偏 RDA 排序双标图、多环境 LFMM2_GC 证据矩阵与 66,082-SV 全基因组曼哈顿图（R / ggplot2 + patchwork）",
     "【专业解析】全面对标 SV-GEA-workflow Fig. 3。(A) N=1,505 个体控制群体结构 PC1–PC5 后的偏 RDA1 vs RDA2 排序（两轴合计解释 45.2% 约束方差），清晰标出 7 个严格 VIF<5 气候驱动箭头与模式 1 七大 TEV 载荷投射；(B) 七大 TEV 跨 14 个核心气候变量的 LFMM2_GC -log10(P) 证据矩阵，可见 SOX5 在 srad_driest (-log10P=13.5)、bio2 (6.7)、bio18 (6.6) 均极显著，ELOVL4 在 elev (6.0)、bio10 (5.3)、bio18 (4.6) 多维命中，PSMC3/STARD13 精准聚焦太阳辐射集群，PDE1C 强命中湿/冷风关联轴；(C) 39 条常染色体 66,082 个 SV 的偏 RDA |z| 曼哈顿全景，红色菱形精确定位模式 1 七大跨洲明星位点。"),
    ("FigM1_05_PCA_genetic_independence_7loci_R.png",
     "图 5. 遗传谱系独立性验证：全基因组 SV PCA (PC1 vs PC2) 上的携带者分布（R / ggplot2）",
     "【专业解析】对标 SV-GEA-workflow Fig. 1 genomewide_pca，直接回应审稿人关于“是否由单一血统/近交漂变导致”的核心质疑。(A) 1,505 只鸡在全基因组 SV PC1–PC2 上呈清晰的三大分离谱系簇：左上角为欧洲群体（橙色），右上角为北美群体（蓝色），中下部为中国与东南亚地方鸡群体。(B–H) 叠加 7 个位点的杂合子（0/1，琥珀色）与纯合子（1/1，深彩色）分布可见：SOX5、ELOVL4、HS3ST5 同时在左上角欧洲簇与中西部青藏/西北簇出现高频纯合/杂合；PSMC3 同时在欧洲簇、北美簇与中国云贵/青藏簇高富集；PDE1C 与 STARD13 则在右上角北美簇与中国北方/高原簇分离富集，构成跨独立谱系趋同保留的硬核证据。"),
    ("FigM1_06_locus_SOX5_SV000026536_A1_R.png",
     "图 6. 明星位点深度图谱 (1/7)：SV000026536_A1 | SOX5 内含子 7.5 kb RSV_INT 插入（bio18 r=-0.35, z=4.50）",
     "【深度解读】全研究最具发表价值的跨洲趋同明星 TEV：完整 7,531 bp 禽白血病内源逆转录病毒（ALV-E / RSV_INT）直接插入鸡经典豆冠与耐寒/散热调控基因 SOX5 内含子（图 F 红色虚线精准落入 Chr1:65.99 Mb 的 SOX5 基因体内）。该插入在欧洲（59.5%, z=-1.47）、青藏高原（13.4%，西藏 E013 高达 60%）与西北高原（9.2%, z=-1.63）三大低夏雨冷凉区同步高频（欧–藏相距 7,259 km，PC 距离 0.53），而在华南湿热区（0.0%）与东南亚（0.0%）完全清零。84 组线性回归 r=-0.37 (P=5.8e-4)，LFMM2_GC 多项寒冷/干燥因子极显著（bio18 p=2.5e-7）。"),
    ("FigM1_07_locus_ELOVL4_SV000019070_A1_R.png",
     "图 7. 明星位点深度图谱 (2/7)：SV000019070_A1 | ELOVL4 上游 9.9 kb 3.0 kb ERV3 插入（bio18 r=-0.22, z=4.29）",
     "【深度解读】3,047 bp 完整 LTR/ERV3（GGERVL-A-int）插入精准位于 Chr3:78.95 Mb 的 TTK 与超长链脂肪酸延长酶 ELOVL4 上游 9.9 kb 启动子/增强子调控区间（图 F）。该插入在欧洲（13.8%）、青藏高原（11.1%，川西 E039=30%，西藏 E013=28%）、华北东北（7.5%，E054=42%）与西北高原（7.1%）四大少夏雨冷凉区跨欧亚 7,627 km（PC=0.37）同步富集，而在华南/东南亚低至 0.8%–1.1%（84 组 r=-0.38, P=4.4e-4）。ELOVL4 催化超长链多不饱和脂肪酸（VLC-PUFA）合成，直接维持低温下细胞膜流动性，生物学机制高度契合。"),
    ("FigM1_08_locus_HS3ST5_SV000018242_A1_R.png",
     "图 8. 候选位点深度图谱 (3/7)：SV000018242_A1 | HS3ST5 上游 22.6 kb 122 bp DNA/TcMar 缺失（bio18 r=-0.24, z=3.72）",
     "【深度解读】122 bp DNA/TcMar（Mariner1b_GG）缺失位于 Chr3:64.35 Mb 硫酸乙酰肝素 3-O-磺基转移酶 HS3ST5 上游 22.6 kb。地理分布上精准复现欧洲（30.2%）+ 西北高原（21.7%，新疆 E009=38%）+ 青藏高原（14.2%，西藏 E017=50%，E016=38%）的跨欧亚三区平行格局（欧–西北相距 6,996 km, PC=0.48），华南与东南亚低至 0.7%–6.0%，与 SOX5、ELOVL4 共同构成冷凉少夏雨适应模块。"),
    ("FigM1_09_locus_chr1_164p9Mb_SV000033590_A1_R.png",
     "图 9. 候选位点深度图谱 (4/7)：SV000033590_A1 | Chr1:164.9Mb 100 bp ERV3 插入（bio18 r=-0.21, z=3.13）",
     "【深度解读】100 bp LTR/ERV3（GGLTR3E1_LTR）插入为全群广布型古老多态（覆盖全部 84 组，全群 AF=42.8%）。跨洲对比呈现北美温带（65.4%, z=-0.90）、西北高原（57.6%, E012=75%, z=-1.63）与欧洲（50.0%, z=-1.47）横跨三大洲（>10,000 km）的少夏雨高富集带，而在热季降水充沛的华南湿热（37.2%）与东南亚热带（28.8%）显著回落，提示可能通过远端顺式元件或邻近连锁受气候梯度选择维持平衡多态。"),
    ("FigM1_10_locus_PSMC3_SV000050372_A1_R.png",
     "图 10. 明星位点深度图谱 (5/7)：SV000050372_A1 | PSMC3 内含子 53 bp CR1 缺失（srad_wettest r=-0.25, z=3.17）",
     "【深度解读】53 bp LINE/CR1（CR1_GG）缺失直接落入 Chr5:22.41 Mb 的 26S 蛋白酶体调节亚基 PSMC3 内含子（紧邻神经肌肉接头蛋白 RAPSN 3.1 kb）。地理分布呈现极强的跨大西洋 + 西南高原三重平行：欧洲（56.0%, 120 W/m², z=-2.21）、北美（51.9%, 153 W/m², z=-1.22，欧美相距 6,620 km 且遗传 PC 距离高达 0.74）以及中国雨季多云低辐射的云贵高原（29.5%, E041=61%, z=-0.49）与青藏（26.6%）均高度富集，84 组线性相关 r=-0.38 (P=3.0e-4)，LFMM2_GC 在 srad_warmest (p=2.5e-5) 与 srad_wettest (p=1.1e-4) 双双强显著。"),
    ("FigM1_11_locus_PDE1C_SV000060661_A1_R.png",
     "图 11. 明星位点深度图谱 (6/7)：SV000060661_A1 | PDE1C 内含子 88 bp CR1 缺失（wind_coldest r=+0.26, z=4.05）",
     "【深度解读】88 bp LINE/CR1-X1 缺失直接砸入 Chr2:48.14 Mb 钙/钙调蛋白依赖性磷酸二酯酶 PDE1C 长内含子（图 F）。北美高风寒区（46.9%，E002 高达 79%, wind_coldest=4.08 m/s, z=+1.93）与中国华北东北（21.9%, E062=40%）及青藏高原（14.7%, E013=32%, z=+0.51）相距 11,998 km（PC=0.58）跨太平洋同步富集，而在风速极低的东南亚热带（4.2%）和华南（8.0%）显著低频（84 组 r=+0.35, P=9.5e-4）。PDE1C 调控血管平滑肌张力与外周微循环血流，高度契合冬季强冷风环境下的体温保持机制。"),
    ("FigM1_12_locus_STARD13_SV000034200_A1_R.png",
     "图 12. 候选位点深度图谱 (7/7)：SV000034200_A1 | STARD13 内含子 1,359 bp CR1 插入（srad_wettest r=-0.22, z=3.68）",
     "【深度解读】1,359 bp 较长片段 LINE/CR1（CR1_GG）插入直接落入 Chr1:173.90 Mb 的 RhoGAP 细胞骨架信号调控基因 STARD13 内含子（图 F）。北美低湿季辐射区（41.4%, E002=52%, z=-1.22）与青藏高原（9.6%, E029=35%, z=-0.30）及云贵高原（8.4%, E031=22%, z=-0.58）相距 12,233 km（PC=0.55）跨洲同步拉升，84 组 r=-0.29 (P=8.2e-3)，LFMM2_GC 连续在 srad_warmest (p=2.1e-5)、srad (p=4.0e-5)、srad_wettest (p=4.5e-4) 显著命中（注：西北高原存在 15.8% 反向次峰，建议结合局域单倍型进一步拆分）。"),
]

def main():
    doc = SimpleDocTemplate(
        str(OUT_PDF), pagesize=landscape(A4),
        leftMargin=MARGIN_X, rightMargin=MARGIN_X,
        topMargin=MARGIN_Y, bottomMargin=12.5 * mm,
        title="模式 1 跨洲平行适应 7 位点：中文详细专业解析与等价 R 语言英文出版图集",
    )
    story = []

    # ==================== PAGE 1: Cover + Core Synthesis + 7-Locus Table ====================
    ban = Table([
        [P("模式 1（跨洲平行气候适应 7 大核心 TEV）：中文详细专业解析与 R 语言英文出版图集", S_TITLE)],
        [P("冷凉少夏雨 (bio18-) · 雨季低辐射 (srad_wettest-) · 冬季强冷风 (wind_coldest+)  |  全英文 SCI 级 R (ggplot2/sf/scatterpie) 图件 + 中文深度解读  |  2026-12-10", S_SUB)],
    ], colWidths=[CONTENT_W])
    ban.setStyle(TableStyle([
        ("BACKGROUND", (0, 0), (-1, -1), NAVY),
        ("TOPPADDING", (0, 0), (-1, 0), 8), ("BOTTOMPADDING", (0, 0), (-1, 0), 2),
        ("TOPPADDING", (0, 1), (-1, 1), 1), ("BOTTOMPADDING", (0, 1), (-1, 1), 7),
        ("LEFTPADDING", (0, 0), (-1, -1), 10), ("RIGHTPADDING", (0, 0), (-1, -1), 10),
    ]))
    story.append(ban)
    story.append(Spacer(1, 3.0 * mm))

    story.append(callout(
        "核心科学发现：为何「模式 1（7 个跨洲平行 TEV）」是 29 个气候 TEV 中最具顶刊发表价值的硬核证据？",
        [
            "• 彻底击破景观基因组学（GEA）头号审稿质疑：单区域高富集位点常被质疑为“群体瓶颈漂变”或“距离隔离（IBD）假阳性”。模式 1 的 7 个 TEV 在地理相隔 6,620–12,233 km、全基因组 SV PC1–PC5 遗传谱系高度分离（PC 距离 0.37–0.74）的欧亚/北美不同大陆上同步高频富集，且两地/三地共享完全一致的极端气候方向（低夏雨、雨季低辐射或冬季强冷风），排除局部 IBD 与单一谱系漂变。",
            "• 严谨的样本量与统计基线：全部结果基于 1,505 只鸡、84 个环境组、66,082 个常染色体 SV 的个体级偏 RDA（Condition PC1–PC5，7 个严格 VIF<5 气候因子）∩ LFMM2_GC ∩ TEV 三重交集，并严格以样本量 n ≥ 58 的 9 大主要地理区域评估跨区平行性（已主动剔除 n=4 南亚单点 E011 的频率噪声）。",
            "• 三大核心适应轴与明星基因：(1) 低夏雨冷凉轴（bio18-）：SOX5（7.5 kb 完整 RSV_INT 插入内含子）、ELOVL4（3.0 kb ERV3 上游 9.9 kb）、HS3ST5 邻近与 chr1:164.9Mb；(2) 雨季低辐射轴（srad_wettest-）：PSMC3（26S 蛋白酶体亚基内含子）与 STARD13（RhoGAP 信号调控内含子）；(3) 冬季强冷风轴（wind_coldest+）：PDE1C（血管平滑肌微循环调控内含子）。",
        ],
    ))
    story.append(Spacer(1, 3.0 * mm))

    story.append(P("表 1. 模式 1 七个跨洲平行气候适应 TEV 完整量化统计与跨区域气候趋同总表", S_H1))
    th = ["#", "SV 位点 / 坐标", "核心基因与位置", "TE 家族与长度", "主导气候 (r / z)", "主富集区 A (AF / Z)", "第二/三独立区 B (AF / Z)", "跨区距离 / PC距离", "生理与进化适应机制"]
    tr = [
        ["1", "SV000026536_A1\nchr1:65.99 Mb", "SOX5\n内含子", "LTR/ERV2 RSV_INT\n7,531 bp INS", "bio18 (-)\nr=-0.35, z=4.50", "欧洲 59.5%\n(z=-1.47)", "青藏 13.4% (峰60%, z=-1.21)\n西北 9.2% (z=-1.63)", "7,259 km\nPC=0.533", "鸡豆冠散热与耐寒发育经典基因，欧–藏–西北冷凉少夏雨跨洲趋同"],
        ["2", "SV000019070_A1\nchr3:78.95 Mb", "ELOVL4\n上游 9.9 kb", "LTR/ERV3 GGERVL\n3,047 bp INS", "bio18 (-)\nr=-0.22, z=4.29", "欧洲 13.8%\n(z=-1.47)", "青藏 11.1% (z=-0.67)\n华北 7.5% / 西北 7.1%", "7,627 km\nPC=0.370", "超长链多不饱和脂肪酸合成，维持低温细胞膜脂流动性"],
        ["3", "SV000018242_A1\nchr3:64.35 Mb", "HS3ST5\n上游 22.6 kb", "DNA/TcMar\n122 bp DEL", "bio18 (-)\nr=-0.24, z=3.72", "欧洲 30.2%\n(z=-1.47)", "西北 21.7% (z=-1.35)\n青藏 14.2% (峰50%)", "6,996 km\nPC=0.482", "硫酸乙酰肝素修饰酶调控区，与 SOX5/ELOVL4 同步冷凉三峰"],
        ["4", "SV000033590_A1\nchr1:164.86 Mb", "远端基因间\n(snoRNA 94kb)", "LTR/ERV3\n100 bp INS", "bio18 (-)\nr=-0.21, z=3.13", "北美 65.4%\n(z=-0.90)", "西北 57.6% (z=-1.63)\n欧洲 50.0% (z=-1.47)", ">10,000 km\n跨三洲", "全群广布古老多态，跨北美/欧洲/西北三大少夏雨区同步高富集"],
        ["5", "SV000050372_A1\nchr5:22.41 Mb", "PSMC3\n内含子", "LINE/CR1\n53 bp DEL", "srad_w (-)\nr=-0.25, z=3.17", "欧洲 56.0%\n(z=-2.21)", "北美 51.9% (z=-1.22)\n云贵 29.5% (z=-0.49)", "6,620 km\nPC=0.741", "26S 蛋白酶体亚基（邻 RAPSN），雨季低辐射阴湿区蛋白稳态修复"],
        ["6", "SV000060661_A1\nchr2:48.14 Mb", "PDE1C\n内含子", "LINE/CR1\n88 bp DEL", "wind_c (+)\nr=+0.26, z=4.05", "北美 46.9%\n(z=+1.93)", "华北 21.9% (峰40%)\n青藏 14.7% (z=+0.51)", "11,998 km\nPC=0.578", "钙调磷酸二酯酶，调控血管舒张与冬季强冷风微循环产热/保温"],
        ["7", "SV000034200_A1\nchr1:173.90 Mb", "STARD13\n内含子", "LINE/CR1\n1,359 bp INS", "srad_w (-)\nr=-0.22, z=3.68", "北美 41.4%\n(z=-1.22)", "青藏 9.6% (z=-0.30)\n云贵 8.4% (z=-0.58)", "12,233 km\nPC=0.546", "RhoGAP 细胞骨架信号调控，北美与西南高原低辐射跨洲平行"],
    ]
    t1 = Table([[P(h, S_TH) for h in th]] + [[P(v, S_TDC if i in (0, 4, 7) else S_TD) for i, v in enumerate(r)] for r in tr],
               colWidths=[6*mm, 28*mm, 23*mm, 28*mm, 25*mm, 26*mm, 45*mm, 22*mm, 70*mm], repeatRows=1)
    st1 = [
        ("BACKGROUND", (0, 0), (-1, 0), NAVY), ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
        ("GRID", (0, 0), (-1, -1), 0.35, BORDER),
        ("TOPPADDING", (0, 0), (-1, -1), 3.0), ("BOTTOMPADDING", (0, 0), (-1, -1), 3.0),
        ("LEFTPADDING", (0, 0), (-1, -1), 3.2), ("RIGHTPADDING", (0, 0), (-1, -1), 3.2),
    ]
    for ri in range(1, len(tr) + 1):
        st1.append(("BACKGROUND", (0, ri), (-1, ri), STAR_BG if ri in (1, 2, 5, 6) else (ALT_ROW if ri % 2 == 0 else colors.white)))
    t1.setStyle(TableStyle(st1))
    story.append(t1)

    # ==================== PAGE 2: R Workflow Server Location, Usage Guide & Evolutionary Defense ====================
    story.append(PageBreak())
    story.append(P("一、等价 R 语言出版级绘图方案：本机服务器目录位置与完整使用指南", S_H1))
    story.append(P("本图集第 3–14 页展示的 12 张全英文 SCI 级大图，均由部署在当前 Ubuntu 工作站上的纯 R 工作流（ggplot2 + sf + scatterpie + ggrepel + patchwork + scales）实时运行生成，所有图内标签均为标准英文 Sans-serif 字体，可直接用于期刊投稿或导入 RStudio 自由微调配色、字号与 DPI。", S_BODY))

    path_h = ["目录 / 文件（本机绝对路径）", "功能定位", "与 Python 原版对应关系 / 输出内容"]
    path_r = [
        ["tev_parallel_adaptation/plotting_R/", "R 语言主工作流根目录", "包含全部 8 个模块化 R 脚本、environment_r.yml 与 README.md"],
        ["  ├─ 00_config_and_helpers.R", "基础配置与 GIS 地图引擎", "统一路径、9 大地理区英文标签/配色、Natural Earth 50M + 中国省界/海疆线 sf 底图与跨洲平滑弧线函数"],
        ["  ├─ 01_plot_climate_maps.R", "三大主导气候因子双地图", "等价 FigM1_01（bio18 / srad_wettest / wind_coldest 全球 + 中国省界放大图）"],
        ["  ├─ 02_plot_global_pie_maps.R", "7 位点全球饼图全景图", "等价 FigM1_02（scatterpie 饼图半径 ∝ √n + 大圆距离/PC 距离虚线弧）"],
        ["  ├─ 03_plot_china_detail_maps.R", "7 位点中国省界精细图", "等价 FigM1_03（中国省界/海疆线饼图 + ggrepel 峰值群体标注 + 6 大区频率热图）"],
        ["  ├─ 04_plot_rda_manhattan_evidence.R", "偏 RDA + LFMM2 + 曼哈顿", "等价 FigM1_04（1,505 个体偏 RDA 双标图 + 14 环境 LFMM2 矩阵 + 66,082-SV 曼哈顿）"],
        ["  ├─ 05_plot_pca_independence.R", "遗传谱系独立性验证图", "等价 FigM1_05（1,505 个体全基因组 SV PC1 vs PC2 携带者基因型叠加）"],
        ["  ├─ 06_plot_locus_deep_dive.R", "单基因 7 面板深度图谱", "等价 FigM1_06–12（支持批量跑全部 7 个位点，或命令行传参单跑 SOX5/ELOVL4/PSMC3 等）"],
        ["  ├─ run_all_module1.R", "一键主控脚本（CLI 入口）", "支持 all / maps / rda_pca / 单基因名 四种运行模式"],
        ["  └─ output_R/", "R 版独立图件输出目录", "存放全部 12 张英文版 300 DPI PNG + Cairo 矢量 PDF（共 24 个独立文件）"],
        ["tev_parallel_adaptation/example_data/", "底层预处理 TSV 输入目录", "84 组频率坐标、1,505 个体基因型/PCA、66,082-SV RDA、±1 Mb LD、35 环境 LFMM2 与 GRCg7b GTF"],
        ["figures/shared/assets/", "GIS 地图底图素材目录", "NE1_50M_SR_W.jpg、world_countries_110m.geojson、china_provinces.geojson、china_maritime.geojson"],
    ]
    t_path = Table([[P(h, S_TH) for h in path_h]] + [[P(v, S_TD) for v in r] for r in path_r],
                   colWidths=[106*mm, 44*mm, 123*mm], repeatRows=1)
    st_p = [
        ("BACKGROUND", (0, 0), (-1, 0), NAVY), ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
        ("GRID", (0, 0), (-1, -1), 0.3, BORDER),
        ("TOPPADDING", (0, 0), (-1, -1), 2.3), ("BOTTOMPADDING", (0, 0), (-1, -1), 2.3),
        ("LEFTPADDING", (0, 0), (-1, -1), 3.5), ("RIGHTPADDING", (0, 0), (-1, -1), 3.5),
    ]
    for ri in range(1, len(path_r) + 1):
        st_p.append(("BACKGROUND", (0, ri), (-1, ri), STAR_BG if ri in (1, 9, 10) else (ALT_ROW if ri % 2 == 0 else colors.white)))
    t_path.setStyle(TableStyle(st_p))
    story.append(t_path)
    story.append(Spacer(1, 2.5 * mm))

    # Code usage block + Evolutionary caveat side-by-side
    cmd_txt = (
        "# 1. 创建并激活 Conda R 环境 (sv_gea_r)\n"
        "conda env create -f tev_parallel_adaptation/environment_r.yml\n"
        "conda activate sv_gea_r\n"
        "cd tev_parallel_adaptation/plotting_R\n\n"
        "# 2. 一键重绘全部 12 张英文版高清 PNG + 矢量 PDF（耗时约 1.5 分钟）\n"
        "Rscript run_all_module1.R\n\n"
        "# 3. 按需单跑某一模块或单个基因（如仅重绘地图，或仅重绘 SOX5 7 面板图）\n"
        "Rscript run_all_module1.R maps         # 仅跑图 1–3（气候地图 + 全球/中国饼图）\n"
        "Rscript run_all_module1.R rda_pca      # 仅跑图 4–5（偏 RDA/曼哈顿 + SV PCA）\n"
        "Rscript 06_plot_locus_deep_dive.R SOX5 # 仅跑 SOX5（可换 ELOVL4/PSMC3/PDE1C/STARD13/HS3ST5）\n\n"
        "# 4. 常见自定义：修改 00_config_and_helpers.R 的 REG_COLORS_EN / alt_col / dpi=600"
    )
    code_box = Table([[P(cmd_txt, S_CODE)]], colWidths=[148 * mm])
    code_box.setStyle(TableStyle([
        ("BACKGROUND", (0, 0), (-1, -1), CODE_BG),
        ("TOPPADDING", (0, 0), (-1, -1), 5.5), ("BOTTOMPADDING", (0, 0), (-1, -1), 5.5),
        ("LEFTPADDING", (0, 0), (-1, -1), 7), ("RIGHTPADDING", (0, 0), (-1, -1), 7),
    ]))

    evo_txt = (
        "<font color='#D97706'>■ 论文写作与审稿防御核心提示（古老多态平行选择 vs 适应性渗入）</font><br/>"
        "1. <b>如何向审稿人解释跨洲共享同一 7.5 kb 完整插入（如 SOX5）？</b><br/>"
        "   同一精确断点独立插入两次同一 7.5 kb RSV_INT 序列的概率几乎为零，因此进化起源必为以下两种机制之一："
        "(a) <b>古老共同祖先多态性（Standing Variation）</b>：插入早于欧亚分化，在欧洲与青藏/西北两地受冷凉少夏雨气候独立正选择拉升；"
        "(b) <b>适应性基因渗入（Adaptive Introgression）</b>：经古代欧亚丝路或近代商业品种单向渗入后，在气候匹配区被自然选择保留、在华南湿热区被淘汰。<br/>"
        "2. <b>一步终极验证建议：</b>从全基因组 SNP VCF 提取 SOX5、ELOVL4、PSMC3、PDE1C 上下游 ±50 kb 侧翼单倍型构建单倍型网络（Haplotype Network）并计算扩展单倍型纯合度（EHH / iHS），即可彻底区分上述两种机制，将本文直接推升至顶刊水准。"
    )
    evo_box = Table([[P(evo_txt, S_BUL)]], colWidths=[122 * mm])
    evo_box.setStyle(TableStyle([
        ("BACKGROUND", (0, 0), (-1, -1), WARN_BG),
        ("LINEBEFORE", (0, 0), (0, -1), 3.0, WARN_BAR),
        ("TOPPADDING", (0, 0), (-1, -1), 5.5), ("BOTTOMPADDING", (0, 0), (-1, -1), 5.5),
        ("LEFTPADDING", (0, 0), (-1, -1), 7), ("RIGHTPADDING", (0, 0), (-1, -1), 7),
    ]))

    side = Table([[code_box, Spacer(3 * mm, 1), evo_box]], colWidths=[148 * mm, 3 * mm, 122 * mm])
    side.setStyle(TableStyle([
        ("VALIGN", (0, 0), (-1, -1), "TOP"),
        ("LEFTPADDING", (0, 0), (-1, -1), 0), ("RIGHTPADDING", (0, 0), (-1, -1), 0),
        ("TOPPADDING", (0, 0), (-1, -1), 0), ("BOTTOMPADDING", (0, 0), (-1, -1), 0),
    ]))
    story.append(side)

    # ==================== PAGES 3–14: ALL 12 ENGLISH R FIGURES + DETAILED CHINESE ANALYSIS ====================
    for fname, title, caption in FIGURES:
        story.append(PageBreak())
        hdr = Table([[P(title, S_H1)]], colWidths=[CONTENT_W])
        hdr.setStyle(TableStyle([
            ("LINEBELOW", (0, 0), (-1, 0), 1.1, STEEL),
            ("TOPPADDING", (0, 0), (-1, -1), 0), ("BOTTOMPADDING", (0, 0), (-1, -1), 1.5),
            ("LEFTPADDING", (0, 0), (-1, -1), 0), ("RIGHTPADDING", (0, 0), (-1, -1), 0),
        ]))
        story.append(hdr)
        story.append(Spacer(1, 1.5 * mm))
        img = fit_image(FIG_DIR / fname, max_w=CONTENT_W, max_h=148 * mm)
        img.hAlign = "CENTER"
        story.append(img)
        story.append(Spacer(1, 1.5 * mm))
        cap_box = Table([[P(caption, S_CAP)]], colWidths=[CONTENT_W])
        cap_box.setStyle(TableStyle([
            ("BACKGROUND", (0, 0), (-1, -1), LIGHT_BG),
            ("LINEBEFORE", (0, 0), (0, -1), 2.5, STEEL),
            ("TOPPADDING", (0, 0), (-1, -1), 3.5), ("BOTTOMPADDING", (0, 0), (-1, -1), 3.5),
            ("LEFTPADDING", (0, 0), (-1, -1), 6.5), ("RIGHTPADDING", (0, 0), (-1, -1), 6.5),
        ]))
        story.append(cap_box)

    doc.build(story, onFirstPage=on_page, onLaterPages=on_page)
    print(f"Built Chinese Analysis + English R Atlas PDF: {OUT_PDF} ({OUT_PDF.stat().st_size:,} bytes)")

if __name__ == "__main__":
    main()
