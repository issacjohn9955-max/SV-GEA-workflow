"""Check standalone supplementary figure folders and QC registry counts."""
import csv
from pathlib import Path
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

print("PASS: 28 supplementary R panels with three formats; QC registry counts validated.")
