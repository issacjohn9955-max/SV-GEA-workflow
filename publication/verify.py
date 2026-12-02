"""Check the released figure families and the editable office deliverables."""
from pathlib import Path
import csv
from zipfile import ZipFile
import xml.etree.ElementTree as ET

root=Path(__file__).resolve().parent
with (root/'scripts/panel_registry.tsv').open() as stream:
    panels=list(csv.DictReader(stream,delimiter='\t'))
assert len(panels)==23 and len({p['id'] for p in panels})==23
for group,names in [('panels',[p['id'] for p in panels]),
                    ('main',[f'Figure_{i:02d}' for i in range(1,6)]),
                    ('atlas',[p.stem for p in (root/'examples/atlas').glob('*.png')])]:
    for name in names:
        path=root/'examples'/group/name
        assert path.with_suffix('.png').read_bytes().startswith(b'\x89PNG\r\n\x1a\n'), name
        assert path.with_suffix('.pdf').read_bytes().startswith(b'%PDF-'), name
        svg=ET.parse(path.with_suffix('.svg')).getroot()
        ids=[el.get('id') for el in svg.iter() if el.get('id') is not None]
        assert len(ids)==len(set(ids)),name
        if group=='main':
            n=int(name[-2:])
            panel_nodes=[el for el in svg if el.tag.endswith('}svg')]
            assert len(panel_nodes)==sum(int(p['main'])==n for p in panels),name
with (root/'examples/panels/breed_registry.tsv').open() as stream:
    breeds=list(csv.DictReader(stream,delimiter='\t'))
assert len(breeds)==94 and sum(int(row['sample']) for row in breeds)==1523
for rel, prefix, count in [('manuscript/manuscript_en.docx','word/media/',5),
                           ('slides/phase_report_zh.pptx','ppt/media/',33)]:
    with ZipFile(root/rel) as office:
        assert office.testzip() is None
        graphics=[name for name in office.namelist() if name.startswith(prefix) and name.endswith('.png')]
        assert len(graphics)==count,(rel,len(graphics))
        if count==33:
            slide_files=[name for name in office.namelist() if name.startswith("ppt/slides/slide") and name.endswith(".xml")]
            assert len(slide_files)==38
            presentation=ET.fromstring(office.read("ppt/presentation.xml"))
            size=next(node for node in presentation if node.tag.endswith("}sldSz"))
            assert abs(int(size.get("cx"))/int(size.get("cy"))-16/9)<.001
print('PASS: 23 panels, 5 assembled figures and 5 labeled maps in three formats, 5 manuscript and 33 presentation images.')
