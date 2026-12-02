"""Generate the editable project update from the figure ordering and run totals."""
import csv
from pathlib import Path
import os
import sys

pub = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(pub.parent))
from figures.shared.catalog import panels
from figures.shared.contract import APPEARANCE, FIGURES

supplement = FIGURES / 'supplement/publication'
slide_dir = pub / 'slides'
with (pub/'scripts/panel_registry.tsv').open() as stream:
    rows = list(csv.DictReader(stream,delimiter='\t'))
slides = [
    ('汇报范围', '本阶段冻结 1,505 只分析面板；1,523 只通过分型审核。区域关联结果来自第 1 号染色体前 10 Mb。'),
    ('个体、分型与环境如何对齐', '从 1,757 个登记记录中保留 1,523 只。5 只环境地点未定，13 只所在小组低于阈值。1,505 只对应 84 个代理点、34 个空间区块。BCF 顺序、逐只环境字段和代理点来源都已核对。'),
    ('三类关联加空间预测', '偏秩相关用实测组频率检验单气候。偏 RDA 把五气候一起入模并按区块置换。LFMM2 使用完整个体剂量，比较单环境、联合环境和潜在因子 K。空间预测使用嵌套区块交叉验证。'),
    ('结果口径与后续替换', 'RDA 在 PC3、PC5、PC10 下整体 P 分别为 0.160、0.085、0.105。区间结果用于验收。全范围关联完成后，替换输入目录、重新生成各张图，再同步更新正文中的数值与解释。'),
]
notes = [
    '1,523 只分型合格，1,518 只有完整气候，1,505 只进入当前共同分析。',
    '按明确登记名称做展示分类。代码行保留原代码，未按代理坐标猜测品种。',
    '底图显示区域气候代理点。编号与品种名录对应，无法定位的个体仍计入品种统计。',
    '中国与邻近地区的代理点。密集点用统一品种编号与右侧名录核查。',
    '列出 94 个登记标签的英文显示名、编号和个体数。相同品种对应多个气候点时沿用同一编号。',
    '对 84 个代理点等权计算，五个气候变量统一标准化用于并排展示。',
    'Pearson 相关用于判断气候变量间冗余，后续结论仍以预设模型为准。',
    'SV PCA 的点为个体，颜色编码 BIO3。此示例来自 10 Mb 区间。',
    '入模 ALT 列数依方法缺失处理和频率变异规则而异。',
    'VIF 对组或个体层显式模型设计计算。虚线标记 VIF = 5。',
    '横轴为 10 Mb 区间的物理位置。测试使用实际可估计的环境组。',
    '红点表示同一环境校正后 q < 0.05 的等位列，须结合校准和结构解读。',
    '黑线表示零假设参考，观察值为基因组控制校正 P。',
    '在相同 PC3 和队列下比较联合 LFMM2 潜在维数 K = 3、5、10。',
    '在 K = 5 的同一批个体、位点上对比标准化效应。',
    '点和箭头分别是环境组排序分数和环境项方向。',
    '按区块限制的整体置换检验。三套 PC 的 P 均未通过 0.05 门控。',
    '候选识别须先通过整体检验，再评估校正后的轴。',
    '偏相关、LFMM2 和共同可估位点数按环境逐项报告。',
    '按区块留出评估。BIO3 的地理＋SV 岭模型 MAE 约 4.44。',
    '每个点在拟合中来自该点所在区块之外的训练数据。',
    '外层留出 34 个空间区块，每个环境组作为一个预测单元。',
    '在相同外层区块做非线性对照，仅用训练组筛选 SV 特征。',
]
atlas = [
    ("全球英文名标注图", "01_global_named"),
    ("西南地区英文名标注图", "02_southwest_named"),
    ("西部和西北地区英文名标注图", "03_west_named"),
    ("南部和东部地区英文名标注图", "04_east_south_named"),
    ("北部和东北地区英文名标注图", "05_north_named"),
]
atlas_note = "引线连接英文品种或原登记代码与环境代理坐标。同坐标多品种共用一处点位。"
current = {
    1: {"Fig1A_map", "Fig1B_bar", "Fig1C_bar"},
    2: {"A_bio3", "B_raincloud", "C_pearson", "D_vif", "E_extremes"},
    3: {"Fig3B_manhattan", "Fig3C_BIO18", "Fig3D_rda_biplot",
        "Fig3E_pc_sensitivity", "Fig3F_qq", "Fig3G_evidence"},
}
scopes = {
    1: "冻结 GEA · 1,505 只 · 84 个环境组",
    2: "冻结 GEA · 84 个环境组等权",
    3: "Chr1:1–10 Mb pilot · Fig. 3A 与正式全基因组关联待完成",
    4: "Chr1:1–10 Mb pilot · 主示例 SV000001443_A1 × BIO18",
}
main_figures = []
for panel in panels():
    if panel.number == 4:
        if panel.stem.parent.name != "SV000001443_A1__BIO18":
            continue
        label = panel.label.split(" · ", 1)[1]
    else:
        if panel.stem.name not in current[panel.number]:
            continue
        label = panel.label
    main_figures.append((f"Fig. {panel.number}{label.split(' · ', 1)[0]}",
                         label.split(" · ", 1)[1], scopes[panel.number], panel.slide or panel.png))

supplement_ids = {1, 2, 5, 8, 9, 10, 11, 14, 15, 17, 18, 20, 21, 22, 23}
assert len(notes) == len(rows)
supp_figures = [
    (f"补充图 S{int(row['id'][:2]):02d} · {row['scope']}", row["title"], note,
     supplement / "panels" / row["id"] / f"{row['id']}.png")
    for row, note in zip(rows, notes) if int(row["id"][:2]) in supplement_ids
]
atlas_figures = [
    ("补充图 · QC 品种地图", title, atlas_note, supplement / "atlas" / name / f"{name}.png")
    for title, name in atlas
]

text = ['---', 'title: "鸡结构变异与环境关联"',
        'subtitle: "冻结队列 · Chr1 前 10 Mb 试跑"', 'date: "2026-12-02"', '---', '']
for title, note in slides:
    text += [f"## {title}", "", note, ""]
for section, title, note, picture_path in [*main_figures, *supp_figures, *atlas_figures]:
    text += [f"## {section} · {title}", "", note, "",
             f"![]({os.path.relpath(picture_path, slide_dir)}){{height=4.25in}}", ""]
(slide_dir / "phase_report_zh.md").write_text("\n".join(text).rstrip() + "\n")

# Native editable objects and one figure per slide, on a 16:9 canvas.
import struct
from pptx import Presentation
from pptx.enum.shapes import MSO_SHAPE
from pptx.dml.color import RGBColor
from pptx.util import Inches, Pt

deck = Presentation()
deck.slide_width, deck.slide_height = Inches(13.333), Inches(7.5)
NAVY, TEAL, SLATE, FAINT, WHITE = ('15283E','287E8E','536A7D','EDF4F7','FFFFFF')


def box(slide, x, y, w, h, color):
    shape = slide.shapes.add_shape(MSO_SHAPE.RECTANGLE,*(Inches(n) for n in (x,y,w,h)))
    shape.fill.solid()
    shape.fill.fore_color.rgb = RGBColor.from_string(color)
    shape.line.fill.background()
    return shape


def label(slide, x, y, w, h, text, size, color=NAVY, bold=False):
    shape = slide.shapes.add_textbox(*(Inches(n) for n in (x,y,w,h)))
    frame = shape.text_frame
    frame.margin_left = frame.margin_right = Inches(0)
    frame.word_wrap = True
    paragraph = frame.paragraphs[0]
    run = paragraph.add_run()
    run.text = text
    run.font.name = APPEARANCE['slides_font']
    run.font.size = Pt(size)
    run.font.bold = bold
    run.font.color.rgb = RGBColor.from_string(color)
    return shape


def picture(slide, path, x, y, w, h):
    with path.open('rb') as stream:
        width,height = struct.unpack('>II',stream.read(24)[16:24])
    r = min(w/width,h/height)
    a,b = width*r,height*r
    slide.shapes.add_picture(str(path),Inches(x+(w-a)/2),Inches(y+(h-b)/2),width=Inches(a),height=Inches(b))


def frame(title, section):
    slide = deck.slides.add_slide(deck.slide_layouts[6])
    box(slide,0,0,13.333,.09,TEAL)
    label(slide,.40,.19,11.9,.30,section,11,TEAL,True)
    label(slide,.40,.52,12.6,.60,title,28,NAVY,True)
    box(slide,.4,7.13,12.53,.016,FAINT)
    label(slide,.40,7.16,9,.28,'鸡 SV–环境关联     阶段汇报',9,SLATE)
    label(slide,12.35,7.16,.55,.28,str(len(deck.slides)),9,SLATE)
    return slide


cover = deck.slides.add_slide(deck.slide_layouts[6])
box(cover,0,0,13.333,7.5,NAVY)
box(cover,.49,1.31,.15,2.26,TEAL)
label(cover,.9,1.39,11.5,1.1,'鸡结构变异与环境关联',38,WHITE,True)
label(cover,.92,2.65,11.4,.65,'冻结队列 · 10 Mb 试跑 · 可复用分析与制图',22,'BCE0E4')
label(cover,.92,5.91,11.4,.45,'2026-12-02  /  阶段汇报',14,WHITE)
for index,(title,note) in enumerate(slides,1):
    slide=frame(title,'分析概览')
    box(slide,.42,1.76,12.49,3.9,FAINT)
    label(slide,.77,2.08,11.66,3.0,note,24,NAVY)
for section, title, note, picture_path in [*main_figures, *supp_figures, *atlas_figures]:
    slide = frame(title, section)
    label(slide, .42, 1.11, 12.4, .46, note, 13, SLATE)
    picture(slide, picture_path, .40, 1.62, 12.50, 5.38)
deck.save(slide_dir / "phase_report_zh.pptx")
