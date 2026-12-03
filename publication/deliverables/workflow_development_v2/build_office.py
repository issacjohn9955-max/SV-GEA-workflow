"""Build the requested one-time editable manuscript and Chinese presentation."""
import argparse
import csv
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from PIL import Image
from pptx import Presentation
from pptx.dml.color import RGBColor
from pptx.enum.shapes import MSO_SHAPE
from pptx.enum.text import MSO_ANCHOR
from pptx.util import Inches, Pt

DIR=Path(__file__).resolve().parent
ROOT=DIR.parents[2]
FONT="Noto Sans CJK SC"
NAVY="17364B"
INK="173143"
TEAL="096A67"
PALE="E7F2EF"
GRAY="506574"
WHITE="FFFFFF"
PAPER="F6F8FA"


def hex_color(hex_value):
    return RGBColor.from_string(hex_value)


def block(slide,x,y,w,h,color):
    shape=slide.shapes.add_shape(MSO_SHAPE.RECTANGLE, Inches(x), Inches(y), Inches(w), Inches(h))
    shape.fill.solid()
    shape.fill.fore_color.rgb=hex_color(color)
    shape.line.fill.background()
    return shape


def textbox(slide,value,x,y,w,h,size,color=INK,bold=False):
    box=slide.shapes.add_textbox(Inches(x), Inches(y), Inches(w), Inches(h)).text_frame
    box.clear()
    box.word_wrap=True
    box.margin_left=box.margin_right=Inches(0)
    box.margin_top=box.margin_bottom=Inches(0)
    box.vertical_anchor=MSO_ANCHOR.TOP
    for index,line in enumerate(value.split("\n")):
        p=box.paragraphs[0] if index==0 else box.add_paragraph()
        p.text=line
        p.line_spacing=1.12
        p.font.name=FONT
        p.font.size=Pt(size)
        p.font.bold=bold
        p.font.color.rgb=hex_color(color)


def fit_picture(slide,path,x,y,w,h):
    with Image.open(path) as image:
        iw,ih=image.size
    scale=min(w/iw, h/ih)
    tw,th=iw*scale,ih*scale
    slide.shapes.add_picture(str(path), Inches(x+(w-tw)*.5), Inches(y+(h-th)*.5), Inches(tw), Inches(th))


def title_slide(slide,row):
    block(slide,0,0,13.33,7.5,NAVY)
    block(slide,.76,.8,.15,4.9,"32A59B")
    textbox(slide,"研究进展 · 2026 年 12 月",1.06,.78,11,.55,17,"9ED5CD")
    textbox(slide,row["title"],1.03,1.55,11.2,2.15,42,WHITE,True)
    textbox(slide,row["lead"],1.08,3.9,11,.7,22,"CFE7E3")
    for i,item in enumerate(row["items"]):
        textbox(slide,item,1.08+i*3.8,5.4,3.65,.55,25,WHITE,True)
    textbox(slide,"研发与阶段性验证 · 正式全基因组 GEA 尚未启动",1.08,6.67,11,.35,14,"A8BDC7")


def add_table(slide,rows):
    table=slide.shapes.add_table(len(rows),len(rows[0]), Inches(.75), Inches(2.64),
                                 Inches(11.85), Inches(2.52)).table
    table.columns[0].width=Inches(4)
    for column in list(table.columns)[1:]:
        column.width=Inches(7.85/(len(rows[0])-1))
    for i,row in enumerate(rows):
        for j,value in enumerate(row):
            cell=table.cell(i,j)
            cell.fill.solid()
            cell.fill.fore_color.rgb=hex_color(NAVY if i==0 else (WHITE if i%2 else PALE))
            cell.margin_left=Inches(.20)
            cell.margin_right=Inches(.10)
            cell.vertical_anchor=MSO_ANCHOR.MIDDLE
            cell.text=value
            p=cell.text_frame.paragraphs[0]
            p.font.name=FONT
            p.font.size=Pt(17)
            p.font.bold=i==0 or j==0
            p.font.color.rgb=hex_color(WHITE if i==0 else INK)


def content_slide(slide,row,count,index,assets):
    block(slide,0,0,13.33,7.5,PAPER)
    block(slide,0,0,13.33,.11,TEAL)
    textbox(slide,f'{row["section"]}  /  {row["scope"]}',.74,.36,11.8,.42,14,TEAL,True)
    textbox(slide,row["title"],.71,.91,12.0,.63,31,NAVY,True)
    textbox(slide,row["lead"],.75,1.75,11.9,.64,19,GRAY)
    if row.get("image"):
        block(slide,.74,2.51,8.14,4.28,WHITE)
        fit_picture(slide,assets[row["image"]],.79,2.56,8.04,4.17)
        for i,item in enumerate(row["items"]):
            block(slide,9.07,2.74+i*1.18,.07,.53,TEAL)
            textbox(slide,item,9.28,2.67+i*1.18,3.2,1.04,17,INK,True)
    elif row.get("table"):
        add_table(slide,row["table"])
        textbox(slide,row["items"][0],.78,5.99,11.7,.54,17,GRAY)
    else:
        for i,item in enumerate(row["items"]):
            y=2.67+i*1.17
            block(slide,.75,y,11.84,.87,WHITE)
            block(slide,.75,y,.09,.87,TEAL)
            textbox(slide,item,1.03,y+.16,11.2,.59,22,INK,True)
    block(slide,.75,7.02,11.85,.012,"D5E1E7")
    textbox(slide,"鸡泛基因组 SV–环境关联  ·  阶段汇报",.75,7.13,10,.29,10,GRAY)
    textbox(slide,f"{index:02d} / {count}",11.65,7.13,.95,.29,10,GRAY)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,default=DIR)
    a=parser.parse_args()
    manuscript=a.output/"manuscript"
    presentation=a.output/"presentation"
    manuscript.mkdir(parents=True,exist_ok=True)
    presentation.mkdir(parents=True,exist_ok=True)
    with TemporaryDirectory(prefix="office_assets_") as work:
        work=Path(work)
        assets={}
        with (DIR/"figure_manifest.tsv").open() as manifest:
            for row in csv.DictReader(manifest,delimiter="\t"):
                target=work/f'{row["id"]}.jpg'
                with Image.open(ROOT/row["file"]) as img:
                    img=img.convert("RGB")
                    img.thumbnail((1800,1600),Image.Resampling.LANCZOS)
                    img.save(target,quality=90,optimize=True,subsampling=0)
                assets[row["id"]]=target
        subprocess.run(["pandoc",str(DIR/"manuscript/manuscript_en.md"),
                        f"--resource-path={work}","--from=markdown+implicit_figures",
                        "--number-sections","-o",str(manuscript/"manuscript_en.docx")],check=True)
        source=json.loads((DIR/"presentation/slides_source.json").read_text())
        ppt=Presentation()
        ppt.slide_width=Inches(13.3333)
        ppt.slide_height=Inches(7.5)
        ppt.core_properties.title="鸡泛基因组结构变异与环境关联"
        ppt.core_properties.subject="研发与阶段性验证"
        for index,row in enumerate(source,1):
            slide=ppt.slides.add_slide(ppt.slide_layouts[6])
            if row.get("kind")=="title":
                title_slide(slide,row)
            else:
                content_slide(slide,row,len(source),index,assets)
            slide.notes_slide.notes_text_frame.text=row["notes"]
        ppt.save(presentation/"research_report_zh.pptx")
        notes="\n\n".join(f'## {i:02d} · {r["title"].replace(chr(10)," ")}\n\n{r["notes"]}'
                          for i,r in enumerate(source,1))
        (presentation/"speaker_notes_zh.md").write_text("# 汇报者备注\n\n"+notes+"\n")


if __name__=="__main__":
    main()
