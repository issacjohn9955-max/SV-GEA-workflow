"""Intact parts restore exactly; a corrupted part cannot replace the target."""
from pathlib import Path
from tempfile import TemporaryDirectory
import json,hashlib,sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from restore_panel_data import restore
with TemporaryDirectory() as temp:
    root=Path(temp);data=b'observed genotype bytes\n'*23;parts=[]
    for i,chunk in enumerate([data[:40],data[40:]]):
        p=root/f'part{i}';p.write_bytes(chunk);parts.append(dict(file=p.name,bytes=len(chunk),sha256=hashlib.sha256(chunk).hexdigest()))
    frozen=dict(bytes=len(data),sha256=hashlib.sha256(data).hexdigest())
    (root/'storage.json').write_text(json.dumps(dict(file='calls.bcf',**frozen,parts=parts)))
    restore(root,'calls.bcf',frozen);assert (root/'calls.bcf').read_bytes()==data
    (root/'calls.bcf').unlink();(root/'part1').write_bytes(b'corrupt')
    try:restore(root,'calls.bcf',frozen)
    except ValueError:pass
    else:raise AssertionError('Corrupt part accepted')
    assert not (root/'calls.bcf').exists()
print('PASS: byte-identical restore; corrupted part rejected')
