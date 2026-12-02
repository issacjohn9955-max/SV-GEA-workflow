"""Build contact sheets for the independently reviewed paper exports."""
import argparse
from pathlib import Path
import re

from PIL import Image, ImageDraw, ImageFont

from shared.catalog import panels
from shared.contract import ROOT


def contact(rows, document_page, out):
    width, height, pad, heading_height = 445, 315, 16, 44
    cols = min(3, len(rows))
    lines = (len(rows) + cols - 1) // cols
    canvas = Image.new('RGB', (cols*width+(cols+1)*pad, lines*height+(lines+1)*pad+heading_height), '#edf0f2')
    draw = ImageDraw.Draw(canvas)
    font = ImageFont.truetype('DejaVuSans.ttf', size=14)
    title = ImageFont.truetype('DejaVuSans-Bold.ttf', size=19)
    draw.text((pad, 12), document_page, fill='#243648', font=title)
    for i, row in enumerate(rows):
        x = pad + i % cols * (width + pad)
        y = heading_height + pad + i // cols * (height + pad)
        with Image.open(row.png) as original:
            thumb = original.convert('RGB')
            thumb.thumbnail((width-14, height-44), Image.Resampling.LANCZOS)
        draw.rectangle((x, y, x+width, y+height), fill='white')
        canvas.paste(thumb, (x+(width-thumb.width)//2, y+7+(height-44-thumb.height)//2))
        label = re.sub(r'^SV\d+_A\d+__\w+ · ', '', row.label)
        draw.text((x+9, y+height-27), label, fill='#243648', font=font)
    canvas.save(out, quality=89, optimize=True)


def render(out):
    out.mkdir(exist_ok=True, parents=True)
    all_rows = list(panels())
    for n in range(1, 6):
        figure = [p for p in all_rows if p.number == n]
        revised = [p for p in figure if p.revision]
        contact(revised, f'Fig. {n} | v2 paper exports', out / f'fig{n}_v2_paper.jpg')
        legacy = [p for p in figure if not p.revision]
        if n == 4:
            for i in range(0, len(legacy), 14):
                key = legacy[i].label.split(' · ')[0]
                contact(legacy[i:i+14], f'Fig. 4 | {key} | A–G', out / f'fig4_baseline_{i//14+1}.jpg')
        elif legacy:
            contact(legacy, f'Fig. {n} | Baseline paper exports', out / f'fig{n}_baseline.jpg')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, default=ROOT / 'figures_current/review')
    render(parser.parse_args().out)
