"""Check standalone figure folders and office figures against their sources."""
from collections import Counter
import csv
from hashlib import sha256
from pathlib import Path
import re
from zipfile import ZipFile
import xml.etree.ElementTree as ET

root = Path(__file__).resolve().parent
supplement = root.parent / "figures/supplement/publication"
with (root/'scripts/panel_registry.tsv').open() as stream:
    panel_ids = [p['id'] for p in csv.DictReader(stream, delimiter='\t')]
atlas_ids = sorted(p.name for p in (supplement/'atlas').iterdir() if p.is_dir())
assert len(panel_ids) == len(set(panel_ids)) == 23 and len(atlas_ids) == 5

for group, names in (('panels', panel_ids), ('atlas', atlas_ids)):
    for name in names:
        folder = supplement/group/name
        assert {p.name for p in folder.iterdir()} == {'plot.R',*(f'{name}.{ext}' for ext in ('png','svg','pdf'))}
        assert (folder/f'{name}.png').read_bytes().startswith(b'\x89PNG\r\n\x1a\n'), name
        assert (folder/f'{name}.pdf').read_bytes().startswith(b'%PDF-'), name
        svg = ET.parse(folder/f'{name}.svg').getroot()
        ids = [el.get('id') for el in svg.iter() if el.get('id') is not None]
        assert len(ids) == len(set(ids)), name
with (supplement/'panels/breed_registry.tsv').open() as stream:
    breeds = list(csv.DictReader(stream, delimiter='\t'))
assert len(breeds)==94 and sum(int(row['sample']) for row in breeds)==1523

for relative, stem, prefix in [('manuscript', 'manuscript_en', 'word/media/'),
                               ('slides', 'phase_report_zh', 'ppt/media/')]:
    folder = root/relative
    source = (folder/f'{stem}.md').read_text()
    images = re.findall(r'!\[[^\]]*\]\(([^)]+\.png)\)', source)
    sources = [(folder / img).resolve() for img in images]
    assert len(sources) == len(set(sources)), f"Repeated artwork in {stem}"
    figures = root.parent / "figures"
    for number in range(1, 5):
        assert any(p.is_relative_to(figures / f"fig{number}") for p in sources), f"Missing Fig. {number}"
    assert all(p.is_relative_to(figures) for p in sources)
    assert all((figures / "fig1/output/qc") not in p.parents for p in sources)
    expected = Counter(sha256((folder/img).read_bytes()).hexdigest() for img in images)
    extension = 'docx' if relative == 'manuscript' else 'pptx'
    with ZipFile(folder/f'{stem}.{extension}') as office:
        assert office.testzip() is None
        graphics = [name for name in office.namelist() if name.startswith(prefix) and name.endswith('.png')]
        assert Counter(sha256(office.read(img)).hexdigest() for img in graphics) == expected
        if relative=='slides':
            slide_files = [name for name in office.namelist() if name.startswith('ppt/slides/slide') and name.endswith('.xml')]
            assert len(slide_files) == len(images) + 5
            presentation = ET.fromstring(office.read('ppt/presentation.xml'))
            size = next(node for node in presentation if node.tag.endswith('}sldSz'))
            assert abs(int(size.get('cx'))/int(size.get('cy'))-16/9)<.001
    print(f"PASS: {len(images)} current and supplementary images match {stem}.{extension}.")
print("PASS: 28 supplementary R panels with three formats; QC registry counts validated.")
