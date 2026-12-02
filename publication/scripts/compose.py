"""Place the existing SVG panels into five vector figures and render derivatives."""
import argparse
import csv
from pathlib import Path
import re
import xml.etree.ElementTree as ET

import cairo
import gi
gi.require_version('Rsvg','2.0')
from gi.repository import Rsvg

NS = 'http://www.w3.org/2000/svg'
LINK = 'http://www.w3.org/1999/xlink'
ET.register_namespace('',NS)
ET.register_namespace('xlink',LINK)
TITLES = [
    'Cohort composition and geographic coverage',
    'Climate, SV structure and input quality',
    'Univariate and latent-factor associations',
    'Multivariate tests and evidence integration',
    'Spatially held-out climate prediction',
]


def tag(name):
    return f'{{{NS}}}{name}'


def panel(path, x, y, width, height, prefix):
    node = ET.parse(path).getroot()
    node.attrib.update(x=str(x), y=str(y), width=str(width), height=str(height))
    ids = {el.get('id') for el in node.iter() if 'id' in el.attrib}
    for el in node.iter():
        for key,value in list(el.attrib.items()):
            if key == 'id':
                el.set(key,prefix+value)
            elif key=='href' or key==f'{{{LINK}}}href':
                if value.startswith('#') and value[1:] in ids:
                    el.set(key,'#'+prefix+value[1:])
            elif 'url(#' in value:
                el.set(key,re.sub(r'url\(#([^)]*)\)',lambda m:f'url(#{prefix}{m[1]})' if m[1] in ids else m[0],value))
    return node


def render(svg, output, width, height):
    source = Rsvg.Handle.new_from_data(ET.tostring(svg,encoding='utf-8',xml_declaration=True))
    rectangle=Rsvg.Rectangle()
    rectangle.x=0; rectangle.y=0; rectangle.width=width; rectangle.height=height
    for extension in ('pdf','png'):
        if extension=='pdf':
            surface=cairo.PDFSurface(str(output.with_suffix('.pdf')),width*.72,height*.72)
        else:
            surface=cairo.ImageSurface(cairo.FORMAT_ARGB32,width,height)
        ctx=cairo.Context(surface)
        if extension=='pdf':
            ctx.scale(.72,.72)
        source.render_document(ctx,rectangle)
        if extension=='png':
            surface.write_to_png(str(output.with_suffix('.png')))
        surface.finish()
    output.with_suffix('.svg').write_bytes(ET.tostring(svg,encoding='utf-8',xml_declaration=True))


def compose(registry, panels, out):
    with registry.open(newline='') as stream:
        rows=list(csv.DictReader(stream,delimiter='\t'))
    out.mkdir(parents=True,exist_ok=True)
    for i,title in enumerate(TITLES,1):
        entries=[r for r in rows if int(r['main'])==i]
        count=len(entries)
        cols=3 if count>4 else 2
        width,height=1600,900
        root=ET.Element(tag('svg'),width=str(width),height=str(height),viewBox=f'0 0 {width} {height}')
        ET.SubElement(root,tag('rect'),x='0',y='0',width=str(width),height=str(height),fill='white')
        ET.SubElement(root,tag('text'),x='36',y='52',fill='#15283E',attrib={'font-family':'sans-serif','font-size':'34','font-weight':'bold'}).text=title
        cell_w=(width-44)/cols
        cell_h=(height-75)/2
        for j,row in enumerate(entries):
            x=22+(j%cols)*cell_w
            y=73+(j//cols)*cell_h
            source=panels/(row['id']+'.svg')
            root.append(panel(source,x+5,y+14,cell_w-10,cell_h-21,f'p{i}_{j}_'))
            ET.SubElement(root,tag('text'),x=str(x+11),y=str(y+24),fill='#15283E',
                          attrib={'font-family':'sans-serif','font-size':'23','font-weight':'bold'}).text=chr(65+j)
        render(root,out/f'Figure_{i:02d}',width,height)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('registry','panels','out'):
        p.add_argument(name,type=Path)
    a=p.parse_args()
    compose(a.registry,a.panels,a.out)
